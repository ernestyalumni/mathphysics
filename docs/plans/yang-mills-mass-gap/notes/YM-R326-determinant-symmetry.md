# YM-R326 | Reversal symmetry of the periodic determinant to third order

## Result

Use the periodic fundamental \(SU(2)\) Wilson lattice with \(b\le N_i\le2b,\ b\ge3\), four directions and \(W=\prod_i N_i\). The action is \(\sum_F(1-\operatorname{Re}U_F)\) in unit quaternions. Let \(D_N\) be the determinant of the ordinary scalar Laplacian on mean-zero vertex functions. Use the chart
\[
       U_{x,i}=g_x e^{v_{x,i}}A_i g_{x+i}^{-1},\qquad
  A_i=e^{a_i},\qquad g_0=1,\quad
  \sum_x v_{x,i}=0,\quad D_1^*v=0                                  \tag{1}
\]
with \(D_1\xi=(\xi_x-\xi_{x+i})_{x,i}\). The variables \(a_i,v_{x,i}\) are imaginary quaternions. Use ordinary counting metrics and \(\sqrt W|da|\) for the constant tuple. Let \(J(a,0)\) be the absolute Jacobian, \(Q_a\) the action Hessian on this ordinary transverse slice at \(v=0\), and \(S_0(a)\) the action at that point.

Write \(\mathcal C\) for the set of collinear tuples, including zero. Suppose
\[
             \max_i N_i|a_i|\le0.55\pi,\qquad
                    b\,{\rm dist}(a,\mathcal C)\le\kappa
\]
with a sufficiently small absolute \(\kappa>0\), and let \(\tilde a\) be obtained by projecting all entries onto a best common line. Define
\[
        g(a)=\log\left(
            W^{3/2}D_N^3 \frac{J(a,0)}{\sqrt{\det Q_a}}\right).
\]
Then the proposed bounds are
\[
 \boxed{\begin{aligned}
   g'''(0)&=0,\qquad \|g''(a)\|\le C b^2\log(2b),\\
   |g(a)-g(\tilde a)|&\le C b^2\log(2b)|a-\tilde a|^2
                            \le C'\log(2b)\sqrt{S_0(a)},\\
   |g(\tilde a)|&\le C .
 \end{aligned}}                                                     \tag{2}
\]
In particular the error can be integrated at bounded log cost for \(t\ge\log^2(2b)\) sufficiently large, independently of \(W/t\).

The ordinary transverse space in (1) need not be preserved by inverting the orientation of the whole lattice at a nonzero constant field. To use this symmetry one must account for the change of slice. The gauge directions are approximate null directions of the full Hessian to third order. Only after accounting for the change of slice do we obtain the vanishing cubic derivative in (2).

## Labels

**conjectured**. Deterministic finite-dimensional argument using the Fourier and twist comparisons of YM-R162 Sections 2–3 and YM-R314 Sections 3–4. It does not require chart coverage, a small-fluctuation probability or a measurement.

## Evidence

### 1. The ordinary determinant at small constants

Let \(\mathscr H\) be the real space of link arrays of mean zero in each direction and color, \(\mathscr X\) the real space of mean-zero vertex arrays in three colors, and \(\mathscr V=\ker D_1^*\cap\mathscr H\). At the constant field define
\[
     B_a\xi=(\xi_x-{\rm Ad}(A_i)\xi_{x+i})_{x,i},\qquad
       M_a=[B_a,\ \iota_{\mathscr V}]:
                 \mathscr X\oplus\mathscr V\longrightarrow\mathscr H .
\]
The inclusion \(\iota_{\mathscr V}\) uses the ordinary counting metric. Let \(H_a\) be the Hessian of the action on the **whole** array of exponential variations \(e^{v_{x,i}}A_i\) at \(v=0\), restricted as an operator to \(\mathscr H\). Translation invariance preserves each Fourier frequency, so this is well-defined. Then \(Q_a=\iota_{\mathscr V}^*H_a\iota_{\mathscr V}\), and
\[
       J(a,0)=W^{-3/2}\prod_i{\rm sinc}^2|a_i|\,
                                          |\det M_a| .             \tag{3}
\]
Indeed projecting the pinned gauge input to mean-zero has one-color Gram determinant \(1/W\). The missing constant gauge component acts by a common conjugation of the constants and is absorbed through the zero mode in a triangular shear. The zero mode with scaled array metric has determinant \(\prod_i{\rm sinc}^2|a_i|\) from the ordinary exponential differential, as in YM-R162 (4)–(6). This calculation uses no commutativity of the constants.

We recall the uniform Fourier bounds needed below. At nonzero frequency put \(z_i=1-e^{2\pi {\rm i} k_i/N_i}\) and \(\rho=|z|\). Scale the gauge columns of \(M_a\) by \(1/\rho\) for estimates, independently of \(a\). This matrix has uniformly bounded norm and inverse under the stated restrictions. The slice Hessian is between \(c\rho^2 I\) and \(C\rho^2 I\) there. At collinear \(a\) these follow from YM-R162 (5) and the three transverse eigenvalues per adjoint color weight. For the extension off that line, the gauge column derivatives of orders one through four cost at most \(C/\rho\). In the Hessian, for \(0\le j\le4\),
\[
                       \|\partial_a^j Q_a(k)\|\le C_j \rho^{2-j}. \tag{4}
\]
For \(j=0,1,2\), the first derivative of a face product in the link variables has symbol \(O(\rho)\) at \(a=0\), changing by at most \(C|a|\le C'/b\le C''\rho\). Its derivatives in \(a\) are bounded. The face deviation at constants and its first two derivatives have orders \(|a|^2,|a|,1\) because a constant commutator has no linear term. Apply the product rule to half the squared deviation, as in YM-R314 (11). For higher orders bounded derivatives and \(\rho\le4\) suffice. Thus moving a distance at most \(\kappa/b\) from \(\tilde a\) changes the scaled chart derivative by \(C\kappa\) and the slice Hessian by \(C\kappa\rho^2\). This gives the asserted inverse and positivity.

For \(a\) on any segment used below, (4) and the corresponding estimates for \(M_a\) give
\[
                 \|\partial_a^4 g(a)\|\le C W\log(2b).             \tag{5}
\]
In fact differentiation of a log determinant four times costs \(C\rho^{-4}\) on each nonzero mode by the inverse bounds and the finite size of each matrix. For the absolute determinant of a complex block use the real part of its log derivative. All ordinary frequencies are counted with the multiplicities of the complexified real map. With centered integer representatives \(\rho\ge c|k|/b\). Summation over four-dimensional shells gives \(C b^4\log(2b)\), while the zero block is smooth with bounded derivatives. All segments from zero to an admissible \(a\), as well as the segment between \(a\) and \(\tilde a\), satisfy the angle and distance restrictions.

At collinear \(a_i=\alpha_i n\), with \(n\) a fixed unit color vector, the quotient of the gauge determinant by the square root of the transverse Hessian determinant on one nonzero mode is the product of the three inverse twisted Laplacian symbols. Specifically YM-R162 (6)–(7) gives
\[
 g(a)=\sum_i\log{\rm sinc}^2|a_i|
                  -2\log(D_N(\theta)/D_N),\qquad
    \theta_i=2N_i\alpha_i,\quad |\log(D_N(\theta)/D_N)|\le C .
\]
The twisted product omits the ordinary zero index even for a nontrivial twist. This proves the last line of (2). In particular \(g(0)=0\).

### 2. Gauge differentiation and the orthogonal complement

For this section fix **one finite lattice** and let \(a\) tend to zero in all twelve coordinates. Constants denoted \(C_N\) here may depend on that lattice. The purpose of this section is the exact vanishing of an ordinary Taylor coefficient. No such size-dependent constant will be used for a uniform remainder.

For \(\xi\in\mathscr X\), define \(K_\xi(v)\) to be the infinitesimal change in exponential coordinates \(v\) of the links \(e^{v_{x,i}} A_i\) under the site rotations \(e^{s\xi_x}\), with \(a\) held fixed. This vector field is smooth in a neighborhood of zero on the full link array space and linear in \(\xi\). We have \(K_\xi(0)=B_a\xi\). Writing \(\mathcal S_a\) for the action in those full coordinates, gauge invariance gives
\[
   \mathcal S_a'(v)[K_\xi(v)]=0,\qquad
   \mathcal S_a''(0)[u,B_a\xi]
                =-\mathcal S_a'(0)[K_\xi'(0)u] .                  \tag{6}
\]
The derivative on the right is on **all** link coordinates, including constants. It is translation invariant and thus has a common entry per direction and color. Restricting to constant changes \(v\) gives a bounded change of variables from the \(a\) derivatives, by the invertible exponential differential near zero. Since
\[
            S_0(a)=2 W\sum_{i<j}
                    |{\rm Im}\,A_i\times{\rm Im}\,A_j|^2,
\]
these entries have size \(O(|a|^3)\). This proves
\(\|H_a B_a\|\le C_N |a|^3\) by (6) and smoothness of the elementary link map. It does not permit setting \(H_aB_a=0\) at a general constant field.

Let \(\mathscr K_a=(\operatorname{ran}B_a)^\perp\) inside \(\mathscr H\), \(\Pi_a\) its orthogonal projection, \(R_a=\Pi_a\iota_{\mathscr V}\) with codomain \(\mathscr K_a\), and \(Q_a^\perp\) the compression of \(H_a\) to \(\mathscr K_a\). These are smooth data near zero, with projections defined using the full-rank matrix \(B_a\). At zero \(\mathscr K_0=\mathscr V\). Near zero \(R_a\) is invertible between the two equal-dimensional spaces, and \(Q_a^\perp\) is positive by continuity from \(Q_0\). In the ordinary unscaled metrics,
\[
           |\det M_a|=\sqrt{\det(B_a^*B_a)}\,|\det R_a| .          \tag{7}
\]
This is block triangular decomposition into gauge directions and their orthogonal complement.

The omitted component of \(\iota_{\mathscr V}\) is \(B_a L_a\) where
\(L_a=(B_a^*B_a)^{-1}B_a^*\iota_{\mathscr V}\) and \(L_0=0\). Hence \(\|L_a\|\le C_N |a|\). Expanding the Hessian compression with \(\iota_{\mathscr V}=R_a+B_a L_a\), using \(\mathscr K_a\subset\mathscr H\) in this expression, gives
\[
              Q_a=R_a^* Q_a^\perp R_a+O_N(|a|^4).                 \tag{8}
\]
Every omitted term pairs \(H_aB_a=O_N(|a|^3)\) with at least one \(L_a\). Taking the log determinant at this fixed positive finite base point is smooth. Combining (7) and (8) therefore yields
\[
 \log|\det M_a|-\tfrac12\log\det Q_a
   =\tfrac12\log\det(B_a^*B_a)-\tfrac12\log\det Q_a^\perp
                                                   +O_N(|a|^4).   \tag{9}
\]

### 3. The reversal and restoration of uniform bounds

Simultaneously reverse all lattice axes by the map \(U_{x,i}\mapsto U_{-x-i,i}^{-1}\). This preserves the Wilson action, since each square is carried to a translated square with possibly a conjugation or reversal. The constant tuple \(a\) goes to \(-a\). In the exponential coordinates of Section 2 the map is exactly the linear isometry
\[
                   v_{x,i}\longmapsto
               -{\rm Ad}(A_i^{-1})v_{-x-i,i}.
\]
It preserves \(\mathscr H\) and sends \(B_a\xi\) to \(B_{-a}\xi'\), \(\xi'_x=\xi_{-x}\). It also intertwines the full Hessians since there is no second coordinate derivative of this transformation. Thus \(B_a^*B_a\) and \(Q_a^\perp\) have the same determinants as their counterparts at \(-a\), respectively. This argument uses no invariance of \(\mathscr V\) under these direction-dependent rotations.

The right side of (9) apart from its error is even, as is the remaining sinc factor in (3). Hence \(g(a)-g(-a)=O_N(|a|^4)\). Smoothness near zero gives \(g'(0)=g'''(0)=0\) for each finite lattice. This is the only outcome used from the size-dependent argument.

For a unit tuple \(u\) supported in just one color coordinate, \(su\) is collinear. Take \(s=c/b\) with a fixed small \(c>0\). The collinear bound and Taylor's formula at zero through degree three, with (5), give
\[
        |g''(0)[u,u]|\le C s^{-2}+C s^2 W\log(2b)
                         \le C' b^2\log(2b).
\]
A common conjugation of all links gives full \(SO(3)\) color symmetry, preserving \(J\) in absolute value and the slice determinant. Each direction pair of \(g''(0)\) therefore has a color matrix proportional to the identity. This follows by commuting with all rotations, or by coordinate half-turns and exchanges. Decomposing a general tuple into its three single-color parts proves the same bound in operator norm. Now use \(g'''(0)=0\) and integrate (5) twice along \(sa,\ 0\le s\le1\). Since \(|a|\le C/b\),
\[
               \|g''(a)\|\le \|g''(0)\|+C |a|^2 W\log(2b)
                                 \le C' b^2\log(2b).
\]
This step uses only uniform bounds.

The derivative at \(\tilde a\) annihilates \(a-\tilde a\), because rotations about the best common line fix \(\tilde a\) and average this increment to zero. The second derivative bound gives the first error comparison in (2). For the final one, let \(d=\max_{i<j}|a_i\times a_j|\). If every vector has length at most \(\sqrt d\), the zero tuple gives squared distance at most \(4d\). Otherwise projection onto the longest vector gives that same bound. The sinc factors in \({\rm Im}\,A_i\) are bounded below, so \(d\le C\sqrt{S_0(a)/W}\). This completes (2).

### 4. Angular integral with an extensive term left outside

Let \(\mathcal A\) be the indicated angle and distance domain in ordinary twelve-dimensional coordinates. For sufficiently large \(t\ge \log^2(2b)\), the angular integral satisfies
\[
 \int_{\mathcal A} e^{-t S_0(a)}
                 \frac{J(a,0)}{\sqrt{\det Q_a}}\,da
           \asymp W^{-9/2}D_N^{-3} t^{-3}\log t .                 \tag{10}
\]
The constants can depend on the fixed \(\kappa\). Indeed for the upper bound,
\[
     C\log(2b)\sqrt{S_0(a)}
                    \le t S_0(a)/2+C'\log^2(2b)/t .
\]
For the lower bound restrict to \(tS_0(a)\le C_0\) with fixed \(C_0\). The correction is bounded there. With \(y_i=W^{1/4}{\rm Im}\,A_i\), the angle caps imply a fixed containing ball in \(y\) and \(da\asymp W^{-3}dy\). The action in the new variables is \(2\sum_{i<j}|y_i\times y_j|^2\). At a largest radius \(r=|y_i|\), integrate the other three vectors in parallel and perpendicular coordinates. The upper contribution is bounded by
\[
          C\int_0^C r^2
               [r\min(r^2,(t r^2)^{-1})]^3\,dr
                                      \le C' t^{-3}\log t .
\]
For the lower comparison take \(2t^{-1/4}\le r\le c_0\), each other parallel component of magnitude at most \(r/2\) and its two-dimensional perpendicular part of norm at most \(c_0/(\sqrt t r)\). Choose \(c_0>0\) small. The cross products are \(O(t^{-1/2})\), the angle caps hold strictly and \(b\,{\rm dist}(a,\mathcal C)\le C t^{-1/4}\) by the preceding distance calculation. These sets give a lower contribution \(c t^{-3}\log t\) by integration of \(dr/r\). This proves (10) including the factor \(W^{-3/2}D_N^{-3}\) in the determinant ratio.

## Not done / not checked

GAP: The comparison concerns the determinant at \(v=0\). It does not integrate the nonlinear modes, control the measure outside the chart, or prove a physical Wilson cost estimate. The approximate null directions in (6) are insufficient to assert exact reversal symmetry of the ordinary determinant away from zero.

## Resume here

Check the gauge derivative in (6) on the full link array, then the factor \(|\det R_a|\) in (7) against the two-sided compression in (8). Verify that the only size-dependent step is the exact cubic cancellation, followed by the uniform derivative argument. In a pressure computation use (10) only after removing or controlling the dependence of the remaining integral on the constants.
