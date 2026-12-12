# YM-R380 | Placement at larger widths by local cube tests and two smoothing scales

## Result

Use the ordinary four-dimensional fundamental \(SU(2)\) Wilson probability, positive integer periods \(b\le N_i\le2b\), \(W=\prod_i N_i\), probability Haar on links, elementary price \(1-\operatorname{Re}U_p\), and coupling \(t\). Put
\[
       L=\log t,\qquad \tau=\sqrt{L/t},\qquad r=t^{-1/8},\qquad
       s_0=r^2,\qquad \sqrt t\le b\le t^{5/8}/L^6 .                 \tag{1}
\]
Use the product chart and ordinary slice of YM-R379. In particular \(d\xi\) has entries \(\xi_x-\xi_{x+i}\), \(\mathscr V\) is the mean-zero co-closed slice of imaginary quaternion links, and \(\Pi_L,\Pi_H\) split it at \(\rho_\infty(p)=\max_i|1-e^{\mathrm i p_i}|<r\) and \(\ge r\). The subscript \(L\) here designates the low projector.

For any fixed \(P>0\), at sufficiently large \(t\) we propose that with probability at least \(1-t^{-P}\) in the original Wilson law, after some choice of wrapping signs there is a representative
\[
 \begin{aligned}
   U_{x,i}&=g_x e^{v_{x,i}} e^{a_i}g_{x+i}^{-1},\qquad g_0=1,\qquad
                                                      v\in\mathscr V,\\
    \max_i N_i |a_i|&<0.55\pi,\qquad b\,{\rm dist}(a,\mathcal C)<\kappa,\\
         b\|\Pi_L v\|_\infty&<\epsilon_*,\qquad
                              r^{-2}\|\Pi_H v\|_\infty<d_* .
 \end{aligned}                                                       \tag{2}
\]
Here \(\mathcal C\) is the set of collinear tuples, and the thresholds in (2) are any fixed small positive constants. The field in (2) is the signed one. No sign change is needed on the event if the four straight handles based at zero already have angles at most \(0.53\pi\).

The stronger range than YM-R379 uses both parts of the small-cube comparison of YM-R374. Its rectangle bound gives the smoothed velocities through frequencies of order \(r^2\). Its general local moment bound gives a different test of the **ordinary transverse projection** between frequencies of order \(r^2\) and \(r\). In particular we do not assume a bound of order \(\tau r\) for the entire array smoothed at \(r\).

## Labels

**conjectured**. Paper argument conditional on YM-R374 (2)–(4) and its small-torus inputs, including the fifth-norm chart. The proof also uses the deterministic interpolation, multiplier and continuation estimates of YM-R379. It does not use high-probability coverage of the large torus as an input. No simulation or formal replay.

## Evidence

### 1. Small cubes and a rectangle bound at all sizes

Choose a fixed large exponent \(A>P+10\), increasing it as needed below, and an even integer
\(m=2\lfloor c\sqrt t/2\rfloor\)
with a sufficiently small fixed \(c>0\). Apply YM-R374 with its small width equal to \(m\). In particular \(m\ge\sqrt L,\ N_i\ge4m\) for large \(t\), and its smaller comparison torus has all periods \(2m\). Choose \(c\) small enough for the finitely many required exponents, first fixing the cutoff exponent for its rectangle tail so the entire list below has failure probability at most \(t^{-P}/2\). Constants in this proof may depend on all these fixed choices. We have \(W\le16t^{5/2}\), so the list of all straight coordinate rectangles with sides through the periods, and their deterministic subdivisions below, is polynomial in \(t\).

By YM-R374 (4) and the union bound, for every listed rectangle of larger side \(n\le m\) the chord is at most \(C\tau\sqrt n\) on a common event. For larger rectangles subdivide each axis into at most \(1+n/m\) intervals of length at most \(m\). A rectangle split by an interior line has chord at most the sum of the two smaller chords. Indeed after changing the basepoints and conjugating one boundary product along a connecting path the common edge cancels, and \(|AB-1|\le |A-1|+|B-1|\) for unit quaternions. Iterate on the lift, which also permits full-period sides. We obtain
\[
              |U_{\partial\mathcal R}-1|
                        \le C\tau\big(\sqrt n+n^2/m^{3/2}\big).     \tag{3}
\]
These estimates are unchanged by any wrapping signs. As in YM-R379 choose signs so that the four based handles \(H_i\) have angles at most \(0.53\pi\), using none if already so. Put \(a_i^0=N_i^{-1}\log H_i,\ A_i^0=e^{a_i^0}\). Then
\[
 \gamma=b^{-1}\max_{i<j}|H_i H_j-H_j H_i|
         \le C\tau(b^{-1/2}+b/m^{3/2}),\qquad
                      b\gamma=o(1).
\]
Indeed \(\tau\sqrt b=o(1)\) and \(\tau b^2/m^{3/2}\le C L^{-23/2}\). By the commutator formula of YM-R379 (4),
\(b\,{\rm dist}(a^0,\mathcal C)\le C\sqrt{b\gamma}=o(1)\).
Rectangles in the constant field \(A^0\) cost \(C n^2\gamma/b\) for sides at most \(n\). This obeys (3) too since \(n^2/b^{3/2}\le C\sqrt n\) for \(n\le2b\).

### 2. The periodic frame and the lowest frequencies

Use exactly the nested grids and periodic frames of YM-R379 Section 2, with scales \(R_k=2b/2^k\) through \(K=\lceil\log_2(2b)\rceil\). Denote the maximum frame discrepancy per edge length at level \(k\) by \(d_k\). We claim
\[
                  d_k\le C\tau(R_k^{-1/2}+b/m^{3/2}).              \tag{4}
\]
Indeed the same paired comparison now has per-length increment \(C\tau(R_k^{-1/2}+R_k/m^{3/2})\) by (3). The sum through a given level is bounded by the right side of (4) since the first summand increases geometrically and the second decreases geometrically. Under (4) the sum of the denominator losses in YM-R379 (5) is at most
\[
        C\tau^2\sum_k R_k^2 (R_k^{-1/2}+b/m^{3/2})^2
                 \le C'\tau^2 (b+b^4/m^3)=o(1).
\]
Starting at \(d_0=0\), take the constant in (4) twice the bound from the sum of numerator increments and increase the lower threshold on \(t\). All normalization factors are then well defined and their accumulated amplification is less than two, closing the induction.

Let \(P_x\) be the resulting periodic frame. For \(1\le n\le n_0=\lceil 1/s_0\rceil\), the short segment bound is
\[
           |P_x U_{x,x+n e_i}-(A_i^0)^n P_{x+n e_i}|
                                              \le C\tau\sqrt n .    \tag{5}
\]
To check this, \(b/m^{3/2}\le C r/L^6\), and \(\sqrt n\le C/r\). On all scales \(R_k\le C n_0\), the second summand of (4) is at most \(C R_k^{-1/2}\). Likewise the chord in (3) for these lengths is at most \(C\tau\sqrt{R_k}\) for sides of size \(O(R_k)\), since \(n_0=o(m)\). Approximate the two endpoints by their lower corners at a grid level with \(R_k\asymp n\). The corners have the same three transverse coordinates. Use the successive nested corner paths to reach the actual endpoints. Each finer scale costs \(C\tau\sqrt{R_l}\) on a bounded number of child edges. Sorting the paths successively from the finest end costs a bounded number of run exchanges per scale for each field with the same bound. These costs sum to \(C\tau\sqrt n\). The segment between the two original corners uses a bounded number of edges at scale \(R_k\). Sorting the two composite paths to a common order proves (5), as in the proof of YM-R379 (6). The constant-field exchanges are included by (3).

Set
\[
                 P_x U_{x,i}P_{x+i}^{-1}=e^{u_{x,i}} A_i^0,
                                  \qquad \|u\|_\infty\le C\tau .
\]
The ordered-product Taylor error and the change from the rotated exponents to the ordinary sum are at most \(C n^2\tau(\tau+1/b)\) by YM-R379 Section 2. Now \(n_0^{3/2}(\tau+1/b)=o(1)\), so (5) implies
\[
          \left|\sum_{j=0}^{n-1} u_{x+j e_i,i}\right|
                                   \le C\tau\sqrt n\qquad(n\le n_0).
\]
Write \(C_s=\chi(\rho_p/s)\) for the smooth scalar multiplier of YM-R379 Section 3, equal to one for \(\rho_p\le2s\), zero from \(4s\) onward, where \(\rho_p^2=\sum_i |1-e^{\mathrm i p_i}|^2\). Partial summation along lines as in YM-R379 (10) therefore gives
\[
                                 \|C_{s_0}u\|_\infty\le C\tau r.    \tag{6}
\]
The kernel first differences and sampled endpoints of the length-\(n_0\) blocks cost \(C s_0\) in total and the partial sums cost \(C\tau\sqrt{n_0}\). Their product is \(C\tau s_0\sqrt{n_0}\le C'\tau r\), since \(n_0\) is comparable to \(s_0^{-1}\). Equivalently this uses a block average, with the inverse length paid by the kernel.

### 3. A second local test for the transverse frequencies

Let \(\Pi\) be the ordinary mean-zero transverse projector on the large torus. It kills \(d\xi\) and all constant arrays and commutes with constant color rotations. Put
\[
               K=(C_r-C_{s_0})\Pi .
\]
We use the same letter for its matrix counting convolution kernel. Write \(K=\sum_s K_s\) by telescoping the scalar cutoffs between successive radii from \(s_0\) to \(r\), doubling at each step and ending at \(r\) with final ratio at most two. In each summand \(s\) denotes its upper radius. Thus
\[
 |K_s(j)|\le C s^4(1+s\,d(j,0))^{-8},\qquad
                \|K_s\|_1\le C,\qquad \|K_s\|_2\le C s^2.          \tag{7}
\]
Here \(d\) denotes maximum circular coordinate distance. The symbol vanishes below radius \(s\) and above \(4s\), and on the shell its derivatives up to order eight cost \(C_j s^{-j}\) by the ordinary projection matrix \(I-zz^*/\rho_p^2\), \(z_i=1-e^{\mathrm i p_i}\). Use the grid summation by parts of YM-R379 (8) through order eight. The bounds are uniform since \(b s_0\to\infty\). In particular
\[
 \|K\|_1\le C L,\quad
 \sum_j d(j,0)|K(j)|\le C/s_0,\quad
 \sum_{d(j,0)\ge m/3}|K(j)|\le C(s_0 m)^{-4}.                      \tag{8}
\]
The last estimate uses geometric summation over the radii. In (1) the last bound is \(O(t^{-1})=o(\tau r)\).

For each large-torus site \(x\) take the closed lifted cube \(Q_x\) of side \(m\) centered at \(x\), with all its internal positive links including tangential boundary links. Call the field good on \(Q_x\) if there are site frames \(q_y\) and imaginary quaternion entries \(B_e\) on the cube such that, for every included link,
\[
        q_y U_{y,i}q_{y+i}^{-1}=e^{B_{y,i}},\qquad
          \|B\|_\infty\le C_1\tau,\qquad
        \left|\sum_{(y,i)\subset Q_x}K_{\cdot i}(x-y)B_{y,i}\right|
                                                       \le C_2\tau r .
                                                                    \tag{9}
\]
The output at \(x\) uses all direction-color components. Constants \(C_1,C_2\) will be fixed uniformly over placements. The test is invariant under site rotations on the cube. It is measurable since the good set is a projection of a closed subset of a product of compact spaces with the stated finite bounds. It is unchanged by a wrapping-sign operation on the large torus, since that operation on the lifted cube is a site gauge. Indeed in each affected axis the signs along this interval can be realized by successive site factors in the center, with their product over axes giving the full gauge. There is no identification of two lifted vertices on \(Q_x\) as \(m<N_i\).

We claim that the original field is good on all these cubes with failure probability at most \(t^{-P}/2\) for large \(t\). Apply YM-R374 (2)–(3) to \(f=t^A{\bf1}_{\{\text{failure of (9)}\}}\) on each cube, with the previously fixed \(A\). We verify the required local moments. In a placement by translation and coordinate reflections on the smaller torus \(D=(2m)^4\), use its ordinary fifth-norm chart at any allowed angular tuple \(a'\), with link fluctuations \(v'\) and no handle weight. The conditional transverse Hessian bound of YM-R351 gives the tilted variance inequality
\[
                  {\rm Var}\,\langle p,v'\rangle
                                  \le C t^{-1}\langle p,D_0^{-1}p\rangle
                                                                    \tag{10}
\]
on that domain, for all real linear tilts, where \(D_0^{-1}\) is the scalar inverse Laplacian with zero constant mode, extended componentwise. The transverse projection in the original bound commutes with this inverse and is a contraction. The curvature hypothesis holds for \(m\le c\sqrt t\) after decreasing \(c\), by absorption of the bounded log Jacobian Hessian. The variance proof by convex exhaustion is the one in YM-R361 (3). Before tilting, \(\mathbb E v'=0\) by translation invariance. Integration of (10) in the tilt parameter gives subgaussian tails of the corresponding scales.

For a single real component of a row of \(K_s\) restricted to this cube, the induced linear functional of \(v'\) uses coefficient array \(p\) on the small torus with \(\|p\|_1\le C,\ \|p\|_2\le C s^2\). This follows from (7) since translation and reflection preserve distinctness of the internal links and reflection of a reversed link changes the sign of its logarithm. These estimates require no matching of large and small Fourier grids. They give
\[
                     \langle p,D_0^{-1}p\rangle\le C s^2.           \tag{11}
\]
Indeed at \(\rho\le s\) use the unitary Fourier bound \(\|p\|_1/\sqrt{|D|}\) and the normalized inverse-square sum \(C s^2\), valid since \(m s_0\to\infty\). At higher frequencies use \(s^{-2}\|p\|_2^2\). Summing the square roots of (11) over the shells gives \(C r\) for the row of \(K\) in the inverse-square-root metric. This uses the geometric sum of the radii.

With conditional failure probability at most \(t^{-32A-2}\), all \(v'\) entries are at most \(C'\tau\) and each of the fixed number of these restricted linear combinations with \(K\) is at most \(C'\tau r\). Use (10)–(11), bounded scalar inverse diagonals for individual entries and a union bound over polynomially many coordinates, taking \(C'\) large enough. Use the chart frame for \(q\) in (9), pulled back to the cube. In this frame a positive link has principal logarithm \(v'_e+a_i'+O((|v'_e|+|a_i'|)^2)\). A reversed link uses its negative, after the corresponding reindexing. The angular terms are constant in each direction, with sizes \(C/m=O(t^{-1/2})\). Their product with the full \(K\) vanishes and the truncated contribution is bounded by \(C m^{-1}(s_0m)^{-4}\) by (8). Every omitted link has starting site at distance at least \(m/3\) for large \(m\). The local quadratic remainders contribute \(C L\tau^2=o(\tau r)\). Hence (9) holds on the small chart event after choosing \(C_1,C_2\) large enough, uniformly in the tuple and every reflected placement. This proves the \(32\)-nd moment condition of YM-R374 with a constant bound, since the failure probability pays \(t^{32A}\). The allowed angular factor there is at least one.

Thus the original probability of failure of (9) at a specified large site is \(O(t^{-A})\). Sum over \(W\le16t^{5/2}\) to obtain the claim. These local tests involve the full original probability. We make no independence assertion about overlapping cubes and choose no random gauge in order to apply the moment comparison.

### 4. Transfer the band bound between gauges

Intersect the two common events of Sections 1 and 3, and choose wrapping signs as above. At any fixed site \(x\) take a good frame from (9) and put \(k_y=P_y q_y^{-1}\) on that cube. For each internal link,
\[
             e^{u_{y,i}} A_i^0=k_y e^{B_{y,i}} k_{y+i}^{-1},
                     \qquad |k_y-k_{y+i}|\le C\tau ,
\]
since the exponents are bounded by \(C\tau\) there. Thus \(|k_y-k_x|\le C\tau d(y,x)\) by a path in the cube. Define the imaginary array \(\xi_y=\operatorname{Im}(k_y k_x^{-1})\) in the cube and zero outside it. Its maximum is at most one. Taking imaginary parts of the link equation gives
\[
         u_{y,i}+a_i^0=(d\xi)_{y,i}+{\rm Ad}(k_x) B_{y,i}
                                      +O(\tau^2(1+d(y,x)))         \tag{12}
\]
on every internal link. Indeed \(k_y k_{y+i}^{-1}=1+(k_y-k_{y+i})k_{y+i}^{-1}\). Replacing its right factor in the difference by \(k_x^{-1}\) costs \(C\tau^2(1+d(y,x))\). The linear term \(k_y B_{y,i} k_{y+i}^{-1}\) can be replaced by its conjugation at \(x\) at the same cost. Both exponential expansion errors are \(O(\tau^2)\). These estimates do not require that the relative frame be close to one throughout the cube.

For this one output site \(x\), extend \(B\) and the remainder in (12) by zero off the internal links. Use the previously defined zero extension of the site array \(\xi\) and apply the difference **after** extension. Keep \(a^0\) constant globally. There is no assertion of (12) at a crossing edge. Each missing term starts at distance at least \(m/3\) from \(x\) for large \(m\).

Apply the row of \(K\) at \(x\). On the full lattice \(K\) kills \(d\xi\) and \(a^0\). The corresponding truncated errors, and the omitted part of the \(u\) sum, cost at most \(C(s_0m)^{-4}\) by (8) and bounded entries of all three arrays. The one constant color rotation at \(x\) commutes with \(K\), so the \(B\) term is bounded by (9). The remainder costs at most \(C\tau^2(L+s_0^{-1})\). Since \(\tau/(r s_0)=t^{-1/8}\sqrt L=o(1)\), we obtain
\[
                                  \|K u\|_\infty\le C\tau r.        \tag{13}
\]
The relative frame and the extension of \(\xi\) may depend on the chosen output site \(x\). The estimate (13) is deterministic given simultaneous goodness, with a bound on every row.

### 5. The two-scale continuation

Use the continuation of YM-R379 Section 4, starting from the frame of Section 2. The path \(e^{\sigma u_{x,i}}e^{a_i^0}\) is represented by \(G_x e^{v_{x,i}}e^{a_i}G_{x+i}^{-1}\) with \(G=1,\ v=0,\ a=a^0\) initially and \(0\le\sigma\le1\). Write \(\xi=G^{-1}\dot G\) with mean zero, \(w=\dot v,\ h=\dot a\). The velocity \(\xi\) in this section is unrelated to the site extension in Section 4. At \(A_i=e^{a_i}\), the exact right-trivialized equation is
\[
 \begin{aligned}
 Y_{x,i}={\rm Ad}(G_x^{-1})u_{x,i}
   &=\xi_x-{\rm Ad}(e^{v_{x,i}}A_i)\xi_{x+i}
              +L_{v_{x,i}}w_{x,i}+{\rm Ad}(e^{v_{x,i}})L_{a_i}h_i\\
   &=M_0(a)(\xi,w,h)_{x,i}+N_{x,i},
 \end{aligned}                                                        \tag{14}
\]
where \(L_z\) denotes the right-trivialized exponential differential and \(M_0(a)\) uses \(v=0\). In this differential the gauge velocity has mean zero and the slice velocity has no constant component. Thus the constant mode of (14) is
\[
  \overline{Y-N}_i=(I-{\rm Ad}(A_i))\bar\xi+\bar w_i+L_{a_i}h_i
                     = L_{a_i}h_i,
\]
which determines \(h_i\) by inversion. Set
\[
 \begin{aligned}
   V&=\|v\|_\infty,\qquad V_r=\|C_r v\|_\infty,\qquad X=\|\xi\|_\infty,\\
   A_f&=\|\nabla\xi\|_\infty+\|w\|_\infty+|h|,\\
   A_0&=\|C_{s_0}\nabla\xi\|_\infty+\|C_{s_0}w\|_\infty+|h|,
                          \qquad A_r=\|C_r w\|_\infty .
 \end{aligned}
\]
By YM-R379 (12)–(15), for the current angular cap and small \(V\),
\[
 \begin{aligned}
 \|\nabla G\|_\infty&\le C(\tau+V+b^{-1}),\qquad
              X\le C(b A_0+s_0^{-1} A_f),\\
 \|N\|_\infty&\le C V(A_f+X),\\
 \|C_r N\|_\infty+\|C_{s_0}N\|_\infty
                 &\le C((V_r+V^2)X+s_0^{-1}V A_f).                 \tag{15}
 \end{aligned}
\]
The first estimate uses the prescribed equality of fields along the flow. The second uses the diameter on the smoothed mean-zero gauge array, and the order-minus-one inverse on the complementary frequencies. For the last line, the term linear in \(v\) on the shifted velocity in (14) is \(-{\rm ad}(v_{x,i}){\rm Ad}(A_i)\xi_{x+i}\). At either smoothing scale \(s\), move the rotated velocity through the scalar convolution at cost \(C s^{-1}V\|\nabla\xi\|_\infty\) by its kernel first moment. The remainder costs \(C V^2 X\), and the \(w,h\) errors cost \(C V A_f\). Use \(C_{s_0}=C_{s_0}C_r\) for large \(t\), so \(\|C_{s_0}v\|_\infty\le C V_r\).

The velocity of the prescribed field satisfies
\[
 \begin{aligned}
 \|C_{s_0}Y\|_\infty+\|K Y\|_\infty
                  &\le C(\tau r+s_0^{-1}\tau(\tau+V+b^{-1})).
 \end{aligned}                                                        \tag{16}
\]
For the first term use (6) and the first moment of the scalar kernel. For the second use (13), the first moment in (8), and the fact that the ordinary projector is a direction matrix times the color identity. In both cases replace the color rotation at each convolution input by the rotation at the output site. Their difference is bounded by \(C d(j,0)\|\nabla G\|_\infty\). This is where dependence of the input frame on the field is accounted for.

Write \(W_a\) for the \(w\)-component of \(M_0(a)^{-1}\). We will use
\[
     \|W_a\|_{\infty\to\infty}\le C L,\qquad
       \|(C_r-C_{s_0})(W_a-\Pi)\|_{\infty\to\infty}
                                                    \le C |a|/s_0 . \tag{17}
\]
The first is YM-R379 (13). For the second, write \(z_i'=1-e^{\mathrm i p_i}\) and \(B_i'=I-e^{\mathrm i p_i}{\rm Ad}(e^{a_i})\). On any shell in (7) the matrix is
\(W_a=I-B'((z')^* B')^{-1}(z')^*\)
by YM-R351 Section 3. At zero background this equals \(\Pi\) on the shell. Uniformly there \(|a|\le C/b=o(s_0)\), so \((z')^*B'\) differs from \(\rho_p^2 I\) by \(O(\rho_p|a|)\), with uniformly bounded inverse after division by \(\rho_p^2\). Angular derivatives of order \(j\le 8\) of \(W_a-\Pi\) cost \(C_j |a|s^{-1-j}\) on a shell of upper radius \(s\). Indeed interpolate in \(a\) to zero. A background derivative of \(B'\) is bounded, one of \((z')^*B'\) is \(O(s)\), and the undifferentiated \(B'\) is \(O(s)\). In the product and inverse rules each frequency derivative loses at most one power of \(s\). The argument of (7) then gives kernel first norm \(C |a|/s\), summable over the shells to \(C |a|/s_0\). All shell symbols are separated from zero. The constant mode uses \(L_{a_i}^{-1}\) on the mean in the \(h\)-component of (14).

Apply the ordinary inverse bound of YM-R379 (13) to \(Y-N\) and \(C_{s_0}(Y-N)\). For \(A_r\), use
\[
        C_r w=C_{s_0}w+(C_r-C_{s_0})W_a Y
                                       -W_a(C_r-C_{s_0})N .
\]
The middle term is \(K Y\) up to cost \(C\tau |a|/s_0\) by (17). We obtain
\[
 \begin{aligned}
 A_f&\le C L\big(\tau+V(A_f+X)\big),\\
 A_0+A_r&\le C L\big(\tau r+s_0^{-1}\tau(\tau+V+b^{-1})
                          +(V_r+V^2)X+s_0^{-1}V A_f\big).           \tag{18}
 \end{aligned}
\]
In particular no bound on \(\|C_r \nabla\xi\|_\infty\) with the smaller scale \(\tau r\) is needed. The gauge potential \(X\) is estimated at \(s_0\).

Choose a large fixed \(K_0\) and work up to possible first exit from
\[
                 V<K_0 L\tau,\qquad
                  V_r+|a-a^0|<K_0 L\tau r                          \tag{19}
\]
or the open angle cap. Set \(B_*=\max(A_f/\tau,(A_0+A_r)/(\tau r))\). Then \(X\le C\tau(br+s_0^{-1})B_*\). On (19), \(V^2\le K_0 L\tau r\) for large \(t\). The independent terms of (18) after division are at most \(C_0 L\) with \(C_0\) independent of \(K_0\), since \(b^{-1}\le\tau\) and \(K_0 L\tau/(r s_0)=o(1)\). The coefficient of \(B_*\) is at most
\[
        C_{K_0}L^2\tau(1+(r s_0)^{-1}+br+s_0^{-1})=o(1).
\]
Indeed \(b r\tau\le L^{-11/2}\) in (1). Thus \(B_*\le 2C_0 L\). For the homogeneous differential set \(Y=0\) and drop all independent terms. The same bound forces zero velocity, using only (15) for the unknowns without the moving frame estimate. Therefore the differential is invertible by equality of dimensions. This proves smooth local solvability of (14), and the exact prescribed path follows from the initial value and its velocity. Choose \(K_0>4C_0\) and integrate on an interval of length at most one to keep (19) strict with room to spare. The angular cap and collinearity bound follow from Section 1, \(b L\tau r=o(1)\), and the initial \(0.53\pi\) handle cap. As in YM-R379, the solution stays in a compact subset with invertible differential for the fixed lattice, so continues through one.

Undo the periodic frame and pin at zero by constant conjugation, preserving the slice and its frequency norms. Since the sharp low projection has first kernel norm at most \(C L^4\) by YM-R379 Section 3 and leaves the same frequencies when composed with \(C_r\),
\[
 \begin{aligned}
  b\|\Pi_L v\|_\infty
             &\le C b L^4 V_r\le C' b L^5\tau r\le C' L^{-1/2},\\
  r^{-2}\|\Pi_H v\|_\infty
             &\le C r^{-2} L\tau(1+L^4 r)=o(1).
 \end{aligned}
\]
This gives both strict size bounds in (2) for sufficiently large \(t\). The two probability failures already budgeted sum to at most \(t^{-P}\). This completes the proposed placement result.

## Not done / not checked

GAP: The argument depends on the local moment comparison of YM-R374 with its short-box pressure and angle hypotheses. In particular (9) is transferred by its general bounded-test theorem. The rectangle estimate alone has not supplied that step. The sharp projection, the overlap between the two local frames and the moving gauge commutator in (16) require separate review.

GAP: A two-sided integral comparison on this enlarged chart, including control of higher pressure errors and the constant coordinates, remains separate. This argument does not control an absolute cost at a physical multiple or imply a continuum mass gap.

## Resume here

Verify the reflected placements of the local band test and its small-torus variance bound (11), then track the two terms of the gauge overlap (12) through the shell operator. For any pressure calculation on the resulting chart, retain the two separate sharp cutoffs of (2).
