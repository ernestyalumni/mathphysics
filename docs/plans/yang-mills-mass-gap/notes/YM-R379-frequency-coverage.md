# YM-R379 | Wilson coverage for a chart with a separated low band

## Result

Use the periodic four-dimensional fundamental \(SU(2)\) Wilson probability, with unit quaternions, probability Haar on each link, action \(\sum_p(1-\operatorname{Re}U_p)\) and coupling \(t\). Let \(b\le N_i\le2b\) be integer periods, \(W=\prod_i N_i\), and set
\[
     L=\log t,\qquad \tau=\sqrt{L/t},\qquad r=t^{-1/8},\qquad
                    \sqrt t\le b\le t^{13/24}/L^6 .                 \tag{1}
\]
Fix any \(P>0\) and sufficiently small fixed positive \(\epsilon_*,d_*,\kappa\). For all sufficiently large \(t\), we propose that with probability at least \(1-t^{-P}\), some choice of wrapping signs gives a representative
\[
 \begin{aligned}
         U_{x,i}&=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},
              &g_0&=1,\qquad v\in\mathscr V,\\
       \max_i N_i|a_i|&<0.55\pi,
              &b\,{\rm dist}(a,\mathcal C)&<\kappa,\\
            b\|\Pi_L v\|_\infty&<\epsilon_*,
              &r^{-2}\|\Pi_H v\|_\infty&<d_* .
 \end{aligned}                                                       \tag{2}
\]
Here \(U\) in (2) denotes the signed field. The slice \(\mathscr V\) consists of ordinary mean-zero co-closed imaginary quaternion arrays, \(\mathcal C\) is the set of collinear tuples, and the exact Fourier cut into \(\Pi_L,\Pi_H\) on the slice uses \(\rho_\infty(p)=\max_i|1-e^{\mathrm i p_i}|<r\) and \(\ge r\), respectively. These are the two separate bounds of YM-R373. If the four straight winding holonomies based at zero already have angles at most \(0.53\pi\), no sign change is needed on the stated event.

The proof starts with the Wilson probability itself. It controls smoothed low components before a gauge continuation, then converts them to the sharp rectangular projection. The support of the local chart integral need not be presumed likely in advance.

## Labels

**conjectured**. Paper calculation using the rectangle argument of YM-R355, the interpolation formulas of YM-R351, and the ordinary constant-background inverse symbols there. The change in width is verified explicitly. The proof does not require the integrated Hessian conclusion or local tails of YM-R373. No measurements or formal replay.

## Evidence

### 1. The rectangle event at the new widths

Write \(d_{\mathcal R}=|U_{\partial\mathcal R}-1|\) for every straight coordinate rectangle on the lift, with sides positive and at most their own periods, and let \(s\) be its larger side. We use
\[
                      d_{\mathcal R}\le C_P s^{2/3}\tau             \tag{3}
\]
simultaneously with failure probability at most \(t^{-P}\). Here and below constants may depend on \(P\). The stated range of YM-R355 stops at \(\sqrt t\), so we check its proof of the maximum estimate in this larger range. We only need Sections 1–3 through the single-interval bound.

For \(1\le s\le2b\), the offset length \(\lceil s^{1/3}\rceil\) fits inside both transverse offset periods. The path count, the number of strip subruns and the number of original rectangles remain polynomial since \(b\le t^{13/24}\). A full transverse side can be split into two positive parts, so the averaged paths use distinct transverse endpoints. The width-one and area estimates of YM-R330 and YM-R338 are uniform in these periods. In the exponential bound of YM-R355 (5), the squared Hessian cost is absorbed by \(s^{5/3}\le C t\), since \(65/72<1\). The single-interval choice of parameter \(\sqrt{tL}/s^{2/3}\) is admissible since \(s^{1/3}\tau=o(1)\). The exact balanced product recurrence of YM-R355 (7) uses only width-one strips, and its linear estimate and smoothed product comparison use \(s\tau^2\log(2s)=o(1)\). For its accumulated midpoint error the ratio to \(s^{2/3}/\sqrt t\) is bounded by
\[
           C s^{11/6}L^{5/2}/t\le C' t^{-1/144}L^{5/2}=o(1),
\]
since \(13\cdot11/(24\cdot6)=143/144\). Thus the same scalar exponential and tail bounds, with a fixed sufficiently large threshold constant, hold on this list. Undo the two offsets at the endpoint layers by YM-R338 (2) at area \(O(s^{4/3})\) as in YM-R355. Union over the polynomial list proves (3), including closing crossings and both-full rectangles. No line order statistic or empirical mean estimate is being extended here.

Changing signs on all wrapping links in any set of axes leaves every rectangle chord unchanged, since the oriented lifted boundary has zero net displacement. Use signs so that every based handle \(H_i\) has angle at most \(0.53\pi\), leaving the field unchanged if already in that cap. Set \(a_i^0=N_i^{-1}\log H_i\) with the principal logarithm and \(A_i^0=e^{a_i^0}\). Full rectangles give
\[
       \gamma=b^{-1}\max_{i<j}|H_iH_j-H_jH_i|\le C b^{-1/3}\tau .
\]
The commutator calculation of YM-R351 (5) gives
\[
       |a_i^0\times a_j^0|\le C\gamma/b,\qquad
                   b\,{\rm dist}(a^0,\mathcal C)\le C\sqrt{b\gamma}=o(1).
                                                                    \tag{4}
\]
In detail, the formula for the commutator norm of two unit quaternions uses twice the cross product of their imaginary parts. On the angle cap the sinc factors for the logarithms are bounded below. For the distance estimate rescale by \(b\) and project the tuple onto a longest axis if the longest vector exceeds \(\sqrt{b\gamma}\), otherwise compare to zero. Consequently for the constant field \(A^0\), exchanging signed runs of lengths at most \(s\le C b\) in two different directions costs at most \(C s^2\gamma/b\le C' s^{2/3}\tau\) by the same formula. We retain this cost in every path exchange.

### 2. From the periodic grid frame to short segment sums

Use the periodic dyadic levels of YM-R351 Section 1. On the lift their positions in axis \(i\) are the distinct integers \(\lfloor j N_i/2^k\rfloor\), \(j\in\mathbb Z\), with \(R_k=2b/2^k\), \(0\le k\le K=\lceil\log_2(2b)\rceil\). They are nested and the last grid contains every site. At a refinement \(k<K\) each positive parent or child length is comparable to \(R_k\), and each parent interval has one or two children. With \(P_0=1\) at the initial based site, apply the ordered multilinear frame update in YM-R351 Section 2. For an edge \(e=(x,y)\) on the lift in one axis with length \(m\), write
\[
                 d_k(e)=|P_x U_{x,y}-A^0_{x,y}P_y|/m ,
                 \qquad d_k=\max_{e\text{ at }k}d_k(e).
\]
Here \(U_{x,y}, A^0_{x,y}\) are ordered segment products. For a winding edge the lifted endpoints use the same frame. We have \(d_0=0\). The paired differences of YM-R351 (7) use only exchanges in a parent cell. By (3)–(4) their per-length error is \(C\tau R_k^{-1/3}\) for either field. They imply
\[
 d_{k+1}\le
     \frac{d_k+C_1\tau R_k^{-1/3}}
          {1-C_2 R_k^2(d_k+C_1\tau R_k^{-1/3})^2},\qquad
              d_k\le C_3\tau R_k^{-1/3}.                            \tag{5}
\]
For the first inequality the denominator bounds the normalization loss of the convex combinations of unit corner transports. The change of interpolation weights in the direction of a child edge is the ratio of child to parent length, preserving coefficient one on the old discrepancy. For the second inequality take \(C_3\) sufficiently large relative to the geometric sum of the numerator increments. Assuming these bounds through any step, the sum of denominator losses is at most \(C\tau^2\sum R_k^{4/3}\le C' \tau^2 b^{4/3}=o(1)\) in (1). Therefore the product of inverse denominators is at most two and every normalizer is positive. This closes the induction. The frame is periodic and agrees on shared faces since active corner transports stay in those faces.

Set \(n_0=\lceil 1/r\rceil\). We claim that for every positive straight segment \(x\) to \(y=x+n e_i\), \(1\le n\le n_0\),
\[
                      |P_x U_{x,y}-(A_i^0)^n P_y|
                                               \le C n^{2/3}\tau . \tag{6}
\]
Take a grid level \(j\) with \(R_j\asymp n\) and \(R_j\ge n\). At each level \(l\ge j\) choose the coordinatewise lower grid corner \(x_l\) of \(x\) on the lift, taking the point itself in a coordinate already on the grid. These coordinates are nondecreasing, \(x_K=x\), and each displacement \(x_l\) to \(x_{l+1}\) is a bounded number of child edges in fixed coordinate order. By (5) the sum of their discrepancies before division by length is at most \(C\tau R_l^{2/3}\). The same holds for the sequence from \(y_j\) to \(y\).

Each of these descending paths can also be taken in **one** fixed coordinate order from its initial corner to its endpoint, with cost \(C n^{2/3}\tau\). To see this, combine successively from the finest end. When the suffix starting at level \(l+1\) is already in coordinate order, its displacement in every coordinate is at most \(C R_l\). Joining the next coarser ordered group and sorting the two lists requires at most six exchanges of two runs, then same-axis merges. Each exchange costs \(C\tau R_l^{2/3}\) by (3)–(4) for both fields. Sum over \(l\ge j\) by geometric decay. All these run lengths are within their periods since \(n_0=o(b)\). Moving across the lift seam preserves the same rectangle bound. Telescoping discrepancies along a path is valid by left and right quaternion norm preservation.

The two lower corners \(x_j,y_j\) agree in every transverse coordinate and are linked by a bounded number of level-\(j\) edges in direction \(i\), possibly none. Compare the ordered paths \(x_j\) to \(x\) followed by \(x\) to \(y\), and \(x_j\) to \(y_j\) followed by \(y_j\) to \(y\). Both are positive-coordinate paths with the same total displacement. Sorting each to a common order costs a bounded number of exchanges with lengths \(O(n)\), hence \(O(n^{2/3}\tau)\) for both fields. The known estimates on the three other path pieces now give (6) by cancellation of unit transports.

At \(n=1\), taking principal logarithms defines \(u\) by
\[
          P_x U_{x,i}P_{x+i}^{-1}=e^{u_{x,i}} A_i^0,\qquad
                           \|u\|_\infty\le C\tau .
\]
For a longer segment, multiplying the links and stripping the final \((A_i^0)^n\) gives the ordered product of
\(\exp({\rm Ad}((A_i^0)^j)u_{x+j e_i,i})\), \(0\le j<n\).
Subtracting the identity and the sum of the corresponding exponents from this product leaves a remainder of norm at most \(C n^2\tau^2\), by twice differentiating the product with all exponents scaled by one common real parameter. The norm of each factor along this path is one. Removing the \(j\)-dependent rotations from the sum costs at most \(C n^2\tau/b\), since \(|a_i^0|\le C/b\). As \(n_0^{4/3}(\tau+1/b)=o(1)\), (6) implies
\[
             \left|\sum_{j=0}^{n-1} u_{x+j e_i,i}\right|
                                  \le C n^{2/3}\tau,\qquad 1\le n\le n_0.
                                                                    \tag{7}
\]

### 3. Smooth and sharp low-frequency cuts

Write \(\rho_p^2=\sum_i |1-e^{\mathrm i p_i}|^2\). Choose a fixed smooth real function \(\chi\), equal to one through 2, supported below 4 on the nonnegative half-line and bounded by one. For \(s\in(0,1/8)\) put \(C_s=\chi(\rho_p/s)\) as a Fourier multiplier on sites or link entries. It equals the identity at all \(\rho_\infty(p)<s\). For \(b s\gg1\) its counting kernel \(K_s\) satisfies
\[
 \begin{aligned}
        |K_s(j)|&\le C s^4(1+s\,d(j,0))^{-6},\\
       \sum_j |K_s(j)|&\le C,\qquad
       \sum_j d(j,0)|K_s(j)|\le C/s,\qquad
       \sum_j |K_s(j+e_i)-K_s(j)|\le C s .                         \tag{8}
 \end{aligned}
\]
Use maximum circular coordinate distance \(d\). For the first bound, count \(C W s^4\) contributing frequencies and sum by parts six times along an axis of largest distance as in YM-R373 Section 2. More explicitly the six symbol differences cost \(C/(bs)^6\) from smoothness and the inverse phase differences cost \(C(b/d(j,0))^6\) away from zero. The same argument with one extra factor \(e^{\mathrm i p_i}-1\) in the symbol gives the pointwise bound with exponent six and prefactor \(C s^5\) for the first difference. Summation gives (8). The power six there may be replaced by any larger fixed integer by the same argument. In particular if \(G\) is a site field and \(f\) an array, matrix multiplication gives the commutator estimate
\[
       \|C_s(Gf)-G C_s f\|_\infty
               \le C s^{-1}\|\nabla G\|_\infty\|f\|_\infty,        \tag{9}
\]
where the gradient denotes nearest-neighbor differences. Use \(\|G_x-G_{x-j}\|\le C d(j,0)\|\nabla G\|_\infty\) along a shortest path. The bound also holds for right multiplication and for fixed shifts of the site field.

We deduce
\[
                         \|C_r u\|_\infty\le C\tau r^{1/3}.          \tag{10}
\]
For the component in direction \(i\), sum the convolution along lines parallel to \(i\). Partition the circular sequence of positions into blocks of length \(n_0\) and at most one shorter final block, fixed independently of the transverse coordinates. On each block use partial summation with the partial sums (7), all bounded by \(C n_0^{2/3}\tau\). This costs the sum of the absolute first differences of the kernel and one endpoint kernel per block in absolute value, times that bound. The first differences summed over all positions cost \(C r\) by (8). The chosen block endpoints have at most \(C(1+r R)\) points in any longitudinal interval of length \(R\), also across the possible shorter block. Thus the number of sampled kernel arguments of distance at most \(R\) is at most \(C(1+rR)(1+R)^3\). With the first bound of (8), summing through \(1/r\) and then over successive dyadic shells gives total endpoint cost \(C r\). Since \(n_0\asymp1/r\), (10) follows.

The exact rectangular low multiplier, including the zero mode on ambient arrays, has maximum-norm operator bound \(C L^4\). In one dimension the inverse Fourier kernel of a consecutive low interval has absolute value at circular distance \(j>0\) bounded by \(C/j\) by the geometric sum, and at zero by one. Take the product of the four first norms. The smooth multiplier \(C_r\) commutes with this cut and equals one on the retained frequencies. On the slice the zero mode is absent.

### 4. Gauge continuation

The argument in this section needs only an initial frame giving \(e^u e^{a^0}\) as above, (4), \(\|u\|_\infty\le C\tau\), and (10). Use an auxiliary parameter \(0\le\sigma\le1\) and prescribe the path \(e^{\sigma u_e}e^{a_i^0}\). Represent it by
\[
             G_x e^{v_e} A_i G_{x+i}^{-1},\qquad A_i=e^{a_i},
\]
starting at \(G_x=1,\ v=0,\ a=a^0\). Choose \(G_x^{-1}\dot G_x=\xi_x\) mean zero in the sites, \(w=\dot v\in\mathscr V,\ h=\dot a\), where the dot denotes differentiation in \(\sigma\). The right-trivialized equation after removing the endpoint frames is
\[
 \begin{aligned}
 Y_e&={\rm Ad}(G_x^{-1})u_e
       =\xi_x-{\rm Ad}(e^{v_e} A_i)\xi_{x+i}
                     + L_{v_e}w_e+{\rm Ad}(e^{v_e})L_{a_i}h_i .
 \end{aligned}                                                        \tag{11}
\]
Here \(L_z\) is the right-trivialized exponential differential. The equation for the prescribed path uses the **left** endpoint rotation on \(u_e\) since its right-trivialized velocity is \(u_e\). Solving (11) and integrating the velocities preserves the exact prescribed equality by its initial value. In particular while this equality holds,
\[
              \|\nabla G\|_\infty\le C(\tau+\|v\|_\infty+b^{-1})   \tag{12}
\]
by the link relation, unitarity, and the angular cap for both backgrounds.

Let \(M_0(a)\) be the right side of (11) at \(v=0\), acting on \((\xi,w,h)\). Its inverse has
\[
       \|\nabla\xi\|_\infty+\|w\|_\infty+|h|
                              \le C L\|M_0(a)(\xi,w,h)\|_\infty .    \tag{13}
\]
Indeed the gauge input has mean zero, and the normalized order-zero multipliers for \(\nabla\xi,w\) have kernels \(O((1+d)^{-4})\) by YM-R351 (11), of first norm \(O(L)\). The zero output frequency returns \(h_i\) by \(L_{a_i}^{-1}\) on the average, uniformly bounded. These estimates use just the angle cap, including noncommuting tuples. All the inverse multipliers commute with \(C_r\). In addition, for
\[
     A=\|\nabla\xi\|_\infty+\|w\|_\infty+|h|,\qquad
     A_s=\|C_r\nabla\xi\|_\infty+\|C_r w\|_\infty+|h|,\qquad
     X=\|\xi\|_\infty ,
\]
we have
\[
                           X\le C(b A_s+r^{-1}A).                  \tag{14}
\]
The smoothed part has mean zero and is bounded by its maximum gradient times the diameter. For the complement use the multiplier \((1-C_r)D^{-1}d^*\) on \(d\xi\) with \(D=d^*d\). A smooth dyadic shell of radius \(s\gtrsim r\) has kernel bounded by \(C s^3(1+s d)^{-6}\) by the argument of (8) with the order-minus-one symbol. Its first norm is \(O(s^{-1})\), and the shell norms sum to \(O(r^{-1})\).

The scalar convolution \(C_r\) commutes with shifts and divergence, so preserves both the mean-zero condition and the slice. For \(Q_{x,i}={\rm Ad}(A_i)\xi_{x+i}\) and any fixed bilinear component of its product with \(v\), use
\[
             C_r(Qv)=Q C_r v+[C_r,Q]v .
\]
The bounds \(\|Q\|_\infty\le X,\ \|\nabla Q\|_\infty\le C A\) and (9) give \(C(X\|C_rv\|_\infty+r^{-1}V A)\) with \(V=\|v\|_\infty\). This is why the linear term does not cost the unsmoothed \(X V\).

Write \(V=\|v\|_\infty,\ V_s=\|C_r v\|_\infty\), and denote the right side of (11) minus \(M_0(a)(\xi,w,h)\) by \(N\). For \(V\) small,
\[
 \begin{aligned}
      \|N\|_\infty&\le C V(A+X),\\
      \|C_r N\|_\infty&\le C\big((V_s+V^2)X+r^{-1}V A\big).         \tag{15}
 \end{aligned}
\]
For the term on the shifted gauge velocity use
\(-{\rm ad}(v_e){\rm Ad}(A_i)\xi_{x+i}+O(V^2 X)\).
Commuting \(C_r\) through multiplication by \({\rm Ad}(A_i)\xi_{x+i}\) in that bilinear expression costs \(C r^{-1}V A\) by (9). The rotation in each direction is constant in the sites. The \(w,h\) terms cost \(C V A\) directly. By (9), (10), (12),
\[
       \|C_r Y\|_\infty
                   \le C\big(\tau r^{1/3}
                           +r^{-1}\tau(\tau+V+b^{-1})\big).        \tag{16}
\]
The dependence on the moving gauge in the initial velocity is paid explicitly in this bound.

For a fixed large \(K_0\) work up to possible first exit from the strict estimates
\[
      V<K_0 L\tau,\qquad V_s+|a-a^0|<K_0 L\tau r^{1/3}              \tag{17}
\]
and the open angular cap. Put \(B_*= \max(A/\tau,A_s/(\tau r^{1/3}))\). Then (14) gives \(X\le C\tau(b r^{1/3}+r^{-1})B_*\). Apply (13) on \(Y-N\) and on \(C_r(Y-N)\), using (15)–(16). In full this gives
\[
 \begin{aligned}
  A &\le C L\big(\tau+V(A+X)\big),\\
  A_s&\le C L\big(\tau r^{1/3}
               +r^{-1}\tau(\tau+V+b^{-1})
                         +(V_s+V^2)X+r^{-1}V A\big).
 \end{aligned}
\]
Under (17) the terms independent of \(B_*\), after division by the respective scales, are at most \(C_0 L\) for all sufficiently large \(t\), with \(C_0\) independent of \(K_0\). Here \(b^{-1}\le\tau\) and \(K_0 L\tau r^{-4/3}=o(1)\). The coefficient of \(B_*\) after division is bounded by
\[
        C_{K_0} L^2 \tau\big(1+r^{-4/3}+b r^{1/3}+r^{-1}\big)
                                                        =o(1).
\]
Indeed \(V^2\le K_0 L\tau r^{1/3}\) for large \(t\), and \(b\tau r^{1/3}\le L^{-11/2}\) by (1). Thus \(B_*\le 2C_0 L\).

For clarity, this is also an inverse test for the differential. If the right-trivialized output is zero, drop the \(Y\) terms. The same inequalities force \(B_*=0\), with no use of (12) for this homogeneous case, and then \(\xi=0\) by its mean condition. The dimensions agree, so the inverse exists smoothly at all points of the bootstrap region. This justifies the differential equation in (11) by ordinary finite-dimensional local existence. Along the solution (12) holds. Choose \(K_0>4C_0\) and integrate the velocity estimates on an interval of length at most one. The inequalities in (17) remain strict with room to spare. Since \(b L\tau r^{1/3}=o(1)\), the angle buffer from \(0.53\pi\) to \(0.55\pi\) and (4) keep the angles strictly inside (2). The closure of these improved bounds is compact for the fixed finite lattice, with nonsingular differential there. Continuation gives the solution through \(\sigma=1\).

### 5. Conversion to the product cut

Undo the initial frame \(P\). After a common right multiplication on the resulting frame, and the corresponding constant conjugation of \(a,v\), it is pinned at zero. This preserves the slice, all Fourier bounds and the angular conditions. Since \(v\) is in the slice, Section 3 and (17) give
\[
          b\|\Pi_L v\|_\infty
             \le C b L^4\|C_r v\|_\infty
             \le C' b L^5\tau r^{1/3}\le C' L^{-1/2}=o(1).
\]
Also
\[
       r^{-2}\|\Pi_H v\|_\infty
                 \le C r^{-2}L\tau(1+L^4r^{1/3})=o(1).
\]
Both fixed thresholds are therefore met, proving (2) on the Wilson event (3). The sign operation was used only to put handles in the smaller cap before starting the construction. This gives the unshifted conclusion there as well.

## Not done / not checked

GAP: The argument presumes the stated rectangle and interpolation inputs. The width change in Section 1, the passage to arbitrary segment sums in Section 2 and the two smoothing commutators in Section 4 require independent review. The lift is used for all straight path and endpoint exchanges.

GAP: Placement is separate from injectivity, high-band integration and the two-sided pressure error. In particular no estimate for the low-frequency integral follows solely by changing a domain in the fifth-norm pressure proof. This calculation gives no physical-scale seed or mass gap.

## Resume here

Audit the factor \(143/144\), the loss of \(L^4\) for the exact cut and the moving frame derivative (12). A possible improvement is to control the ordinary transverse part of the smoothed velocities more sharply than the full smoothed arrays, using estimates on embedded smaller cubes.
