# YM-SEED57d. The leading projected coefficient comes from the normal difference

## Result

Use the infinite matrix B, the constant extension \(\mathsf S\) and the curl projection \(\Pi\) of SEED57. There is a deterministic face vector \(z_R\) with
\[
 \boxed{\displaystyle
 \|\Pi B\mathsf S u-u_{12}\Pi z_R\|_{\ell^2}\le C R^{9/4}|u|,
 \qquad A_R=\|\Pi z_R\|_{\ell^2}^2,\qquad
                   \lim_{R\to\infty}R^{-5}A_R=c_\psi>0.}           \tag{1}
\]
For \(B_K\) add \(CR^8 K^{-5}|u|\) to the right side. This uses the same time-first paths and spatial 12-face test. The \(R^5\) squared bound of SEED57 (2) is sharp in these coordinates. Only one constant input component contributes at that order.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED51, SEED53 and SEED57. An author-side reader checked the three-coordinate strip and the unique leading incidence. The independent SEED57 audit also identified the high-frequency lower bound for input 12. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED53-plane SEED55b-sources SEED57-signed
do
    git show 09a3d3d92:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Three-coordinate output

Use \(g=(A_4^{-1}h)_{12},\ v=d_1^* A_4^{-1}h,\ w=d_2 A_4^{-1}h\) of SEED57 with \(h_{12}=R^5 A_{\rm sp}^3\psi_R\) on time zero, \(\psi_R(x)=\psi(x/R)\). Take a unit input u. Terms with a local output have squared counting norm \(O(R^4)\). Strip outputs from SEED57 (3) with \(\nu=3\) have the same bound. Indeed their row multiplicity on a dyadic shell of radius t is at most \(Ct\), giving \(Ct^2 E_t\) in squared norm in SEED57 (4). Sum the norms over dyadic shells.

For \(\nu=2,\ \mu<2\), consider one incidence with coefficient \(c(y)\) a signed multiple of a translated component of v or w. Its strip output in component \(\mu2\), supported on \(x_3=0\), is
\[
     z(x_0,x_1,l)=\sum_{y_2,y_3} c(x_0,x_1,y_2,y_3)s_l(y_2).
\]
Here \(s_l\) is the signed interval indicator of SEED57. Then
\[
        \|z\|_{\ell^2}^2\le CR^5,\qquad
             \|\nabla_{012}z\|_{\ell^2}^2\le CR^4 .                \tag{2}
\]
The first bound is SEED57 §2. For differences in coordinates 0 and 1, differentiate the full expression **before** splitting into shells. The multiplicity estimate on the differenced coefficient costs at most
\[
 Ct^3\sum_{y:\,1+|y|_\infty\asymp t}|\nabla c(y)|^2
                     \le Ct^3\min(R,R^{16}t^{-16})
\]
per shell in squared norm, allowing fixed enlargements. Indeed the total squared norm of a second difference of g is at most \(C\|h\|_{\ell^2}^2\le CR\) by its Fourier multiplier. Use SEED51 (2) for the far shells. For the difference in l use
\[
 z(x_0,x_1,l-1)-z(x_0,x_1,l)
  =\sum_{y_3}c(x_0,x_1,l,y_3)
      -{\bf1}_{l=0}\sum_{y_2,y_3}c(x_0,x_1,y_2,y_3).
\]
The two parts cost \(Ct E_t\) and \(Ct^2 E_t\) respectively on a shell by Cauchy–Schwarz. The latter includes the possible jump at the origin. Summing each set of dyadic norms proves (2).

Write \(\lambda_j=4\sin^2(k_j/2)\), use sums of these for multi-index subscripts and probability Lebesgue measure on each frequency circle. Integrating the projection diagonal in \(k_3\) gives
\[
   \int\frac{\lambda_\mu+\lambda_2}{\lambda_{012}+\lambda_3}
                    \frac{dk_3}{2\pi}\le C\sqrt{\lambda_{012}} .
\]
Thus the projected squared norm is at most \(C\|z\|_{\ell^2}\|\nabla_{012}z\|_{\ell^2}\le C'R^{9/2}\) for each of the fixed incidence types.

### 2. The two-coordinate plane

Only the strips \(\mu=0,\nu=1\) remain. Sum their coefficient in coordinates 2 and 3 as in SEED57 §3. Differences in those coordinates vanish. For a surviving difference in coordinate 1 the transform in (7) there is bounded in modulus by
\[
 C_J R^8(1+R|k_1|)^{-J}\lambda_1^3/\lambda_{01}
\]
because the difference cancels the division in (6) there. Its projected squared norm is \(O(R^4\log(2R))\). Indeed integration in \(k_2,k_3\) of \(1/\lambda_{0123}\) costs at most \(C\log(2+1/\lambda_1)\) and the integral in \(k_0\) of \(1/\lambda_{01}\) costs at most \(C/\sqrt{\lambda_1}\). The remaining integral is bounded by
\[
 C_J R^{16}\int_{-\pi}^{\pi}
      (1+R|k_1|)^{-2J}\lambda_1^{11/2}
                         \log(2+1/\lambda_1)\,dk_1
                                  \le C R^4\log(2R).
\]

The only coefficient with a normal difference is \(w_{012}=D_0 g\) with \(D_0\) the forward time difference. Indeed the action uses only \(v_1,v_2\) and the other nonzero cube component is a difference in coordinate 3. In the 012 cube the two three-face routes of SEED53 §3 have exactly one shifted face with prefix in direction 0. This is the 12 face shifted by one positive time step. Its commutator with the linear prefix has coefficient of magnitude 2. Its local argument reads \(u_{12}\), and its 01 strip gives precisely \(u_{12}z_R\). Define \(z_R\) with the actual sign in B. The skew counterpart has local output, already included in §1.

For the spatial frequency line write \(\widehat\psi_R(k_1,0,0)=\sum_{x\in\mathbb Z^3}\psi(x/R)e^{-ik_1x_1}\). The signed interval difference in SEED57 (6) and the 01 projection diagonal give the exact squared coefficient
\[
 A_R=4R^{10}\int
 |\widehat\psi_R(k_1,0,0)|^2\lambda_1^5
           \frac{\lambda_0}{\lambda_{01}}
           \frac{1}{\lambda_{0123}}\ \frac{d^4 k}{(2\pi)^4}.        \tag{3}
\]
The possible origin jump in that difference vanishes because the spatial sum at each time is zero. Set \(q=R k_1\). By Riemann sums, \(R^{-3}\widehat\psi_R(q/R,0,0)\) tends to the continuous transform \(\widehat\psi(q,0,0)\) in the same convention. It is bounded by \(C_J(1+|q|)^{-J}\) on the rescaled interval. Also \(R^2\lambda_1\le q^2\), and \(1/\lambda_{023}\) is integrable in the three remaining frequencies. Dominated convergence gives
\[
 c_\psi=4\int_\mathbb R q^{10}|\widehat\psi(q,0,0)|^2\frac{dq}{2\pi}
      \int_{[-\pi,\pi]^3}\frac{1}{\lambda_{023}}
                                   \frac{dk_0\,dk_2\,dk_3}{(2\pi)^3}.
\]
It is positive by the nonzero integral of the bump. Even \(1\le |k_0|\le2\) gives a positive contribution to the limit. Combining these estimates proves (1), with the truncated version following from the tail after SEED57 (5).

## Not done / not checked

**GAP:** Sharpness here concerns a deterministic coefficient of one projected source. It supplies no lower bound for a Wilson conditional expectation. Other sources and the actual squared residual may change the final order.

## Resume here

Insert (1) into SEED57b (9) with the actual orientation-12 residual. For the signed equation examine the degree-three sine source and the derivative of Q, which previously shared the \(R^5\) coefficient budget.
