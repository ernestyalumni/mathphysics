# YM-SEED54c. A second characteristic equation for the Wilson cosine

## Result

For the scalar probe L of SEED51 on the original periodic Wilson field, the entire exterior prediction bound can be squared. With \(\beta\ge1,\ R\ge1,\ C_0 R\le d\le s\), I get
\[
 \boxed{\displaystyle
       \|E[L-EL\mid\mathcal H_d]\|_2
         \le C\left[(R/d)^{16}+R^{16}/s^{12}+R^8/\beta\right].}   \tag{1}
\]
The same statement holds for each real cosine in the defining spherical integral. The proof uses the exact lattice quadratic coefficient, a parallel flow on the links, and the color decomposition of SEED53 §3. It needs neither the first-action asymptotic nor the local pressure estimate of SEED54. It does **not** give (1) for a complex exponential.

The key is to keep the signed error in the equation for the cosine. The first-order residual multiplies a sine. Its expectation against a distant test solves a second equation with zero initial value. The derivative of the leading local error in this second equation vanishes at the identity by perpendicularity. Two distant derivatives vanish exactly.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED4 (6), SEED51 and the local algebra of SEED53. The PI supplied the parallel framed flow and the parallel score moment identity in the review of SEED53. Two author-side readers checked the derivative placements, separation and moment bounds. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED51-prediction SEED53-plane SEED53b-susceptibility
do
    git show c6ab6fbac:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The original real observable

Take the ordinary SU(2) Wilson law at density proportional to \(e^{-\beta S}\) against product probability Haar on sides \(4s,8s,8s,8s\), \(S=\sum_p(1-\operatorname{Re}U_p)\) in unit quaternions. The exterior \(\mathcal H_d\) contains all raw links based at periodic maximum distance at least d from the probe center. Use the coordinate frame \(g_x\) of SEED51 on a lift from that center, and \(F(p)=\sqrt\beta\,\operatorname{Im}(g_x U_p g_x^{-1})\) for faces based at x. Write \(F_n(u)=\sum_p u(p)n\cdot F(p)\) and \(F_i(p)=i\cdot F(p)\). Fix the unit color n. Put
\[
 H=F_n(h),\quad h=R^5 A_{\rm sp}^3\psi(\cdot/R)
     \ \text{on time-zero spatial 12-faces only},\quad
 L=\int_{S^2}\cos H\,d\sigma(n)
\]
with the fixed bump, positive spatial Laplacian and probability measure of SEED51. Below the symbol H keeps n fixed. Use \(r_x=1+|x|_\infty\) and put
\[
          \mathcal E=(R/d)^8+R^8/s^6+R^4/\sqrt\beta .
\]
We can assume \(\mathcal E\le1\), since the cosine is bounded. Constants may depend on the bump.

As in SEED51 §§1–2, take
\[
 \begin{split}
    v=d_1^*A_4^{-1}h,\qquad &w=d_2A_4^{-1}h,\qquad
              v_J=\chi_J v,\quad w_J=\chi_J w,\\
    B=\lfloor s/10\rfloor,\qquad &T=\lfloor d/128\rfloor,\qquad
              T'=\lfloor T/8\rfloor,\qquad b=v_T,\quad b'=v_{T'} .
 \end{split}
\]
Here \(A_4\) is the infinite face Laplacian and \(\chi_J\) is one through radius J and zero outside \(2J\) with lattice differences \(O(1/J)\). Increase \(C_0\) so even \(T'\) covers the incidence neighborhood of h with ample margin. Then
\[
  h=d_1v_B+d_2^*w_B+e_B,\qquad \|e_B\|_{\ell^1}\le CR^8/s^6,
       \qquad (d_1 b,h)=(d_1 b',h)=(\Pi h,h)=c_R\ge0,              \tag{2}
\]
with \(\Pi\) the infinite curl projection. The remainder \(e_B\) is supported at radii at least \(B-O(1)\). Only the parallel color n is varied in this proof.

### 2. Fourth norm of the distant score

Let \(D_a\) be the divergence-free SEED51 variation with deterministic edge coefficients a, left generator \(a(e)g_x^{-1} n g_x\) at edge e based at x. Put \(\partial_a=\beta^{-1/2}D_a,\ Z_a=\sqrt\beta D_a S\). Haar integration by parts gives \(E[Z_a Y]=E[\partial_a Y]\). For \(B_a(x)\) the signed sum of a on the path to x,
\[
      (D_a g_x)g_x^{-1}=n B_a(x).
\]
Every coordinate prefix is a canonical path. For an inverse step the tail of the positive link is reached just after the step. In particular the parallel frame direction \(g_x^{-1}ng_x\) is invariant under this variation. For e from x to y the framed motion is exactly
\[
 U_e^g(t)=e^{tn(B_a(x)+a(e))}\,U_e^g(0)\,e^{-tn B_a(y)} .
\]
The site rotations cancel in the real face trace. This leaves only the rotations \(e^{tn a(e)}\) on the positive edges, with the corresponding reversed products on inverses.

In a face p at framed identity the second derivative of \(1-\operatorname{Re}U_p\) is \((d_1a)(p)^2\). For the actual framed links each second derivative term is multilinear in the four link factors or their inverses, with insertions of the unit generator. Replacing the factors by identities costs at most
\[
 C\left(\sum_{e\in p}|a(e)|\right)^2
                   \sum_{e\in p}|U_e^g-1|
\]
by telescoping. Use the SEED4 (6) moments and the coordinate paths of SEED8b to bound each link deviation in second norm by \(Cr_{x_p}/\sqrt\beta\). The identity
\(E Z_a^4=3E[Z_a^2D_a^2 S]\) follows by applying integration by parts to \(Z_a^3\). Consequently
\[
 \|Z_a\|_4^2\le3\|D_a^2 S\|_2
 \le C\left[\|d_1a\|_{\ell^2}^2+
            \frac1{\sqrt\beta}\sum_p r_{x_p}
                         \left(\sum_{e\in p}|a(e)|\right)^2\right]. \tag{3}
\]
Here and below probability norms are unconditional.

Apply (3) to either \(a=v_B-b\) or \(a=v_B-b'\). By SEED51 (2) beyond radius comparable with d, \(|a(e)|\le CR^8 r_{x_e}^{-9}\) and the first differences cost \(CR^8 r_{x_e}^{-10}\), including the cutoff differences. Thus
\[
 \|Z_a\|_4^2\le C\left[(R/d)^{16}
                 +\frac{R^{16}}{d^{13}\sqrt\beta}\right]
                   \le C\mathcal E^2.                            \tag{4}
\]
The second four-dimensional shell sum has power \(4+1-18=-13\). Use \(R^4/d^5\le1\) to bound its term by the product of the first and third summands of \(\mathcal E\). The fourth-norm version of SEED51 (5) costs \(C(R^8/s^6+R^4/\sqrt\beta)\) by using eighth moments in the products of SEED51 (4). Together with (4) it gives
\[
                       \|H-Z_{b'}\|_4\le C\mathcal E .             \tag{5}
\]

### 3. Differentiate the leading error, leaving its remainder untouched

There is a real decomposition
\[
 \begin{split}
 H&=Z_b+J+\mathcal D,\\
 J&=Z_{v_B-b}+F_n(e_B)+Q,\qquad
 Q=\sum_\nu c_\nu F_{i_\nu}(p_\nu)F_{j_\nu}(q_\nu),\\
 \|\mathcal D\|_2&\le CR^5/\beta,\quad
 \sum_\nu |c_\nu|\le CR^4/\sqrt\beta,\quad
 \sum_\nu |c_\nu|(r_{x_{p_\nu}}+r_{x_{q_\nu}})
                         \le CR^5/\sqrt\beta .                    \tag{6}
 \end{split}
\]
The two colors in each product are the two perpendicular directions in an oriented orthonormal basis ending in n, in either order. To see this, use (2) and apply SEED53 (8) to \(F_n(d_1v_B)-Z_{v_B}\) and to the cube derivative paired with \(w_B\). The local expansion applies on this entire lift. Indeed the path interchanges involve at most \(Cr_x\) faces at radii at most \(Cr_x\) at each base x, staying within its coordinate rectangle enlarged by a fixed number of incidence steps. The product remainder in SEED53 (9) uses unit quaternion norms and sums of pairwise deviations. There is no smallness condition on \(r_x/\sqrt\beta\). The three-face cube products and the one-link frame rotations use this same bound. Thus each incidence has total quadratic coefficient \(Cr_x/\sqrt\beta\) as an upper bound, and second-norm remainder at most \(Cr_x^2/\beta\). Sum using
\(\sum_x r_x^j(|v(x)|+|w(x)|)\le CR^{3+j}\) for \(j=1,2\) from SEED51 (2). This proves (6) without any restriction \(B\le\beta^{1/8}\).

I claim
\[
              \|J\|_4\le C\mathcal E,\qquad
              \|\partial_{b'} J\|_2\le CR^5/\beta .                \tag{7}
\]
For the first bound use (4), (2) and the uniform eighth moments of the scaled faces. For the derivative there are three cases.

* \(D_{b'} Z_{v_B-b}=0\). The varying directions at all tails in the distant score are unchanged under the parallel flow. No face incident to its support meets the smaller variation, since the distant support starts beyond T and \(2T'+O(1)<T\).
* \(D_{b'}F_n(e_B)=0\). No incident link is varied and the frame rotation is about n itself.
* For \(i\perp n\), \(\|\partial_{b'}F_i(p)\|_4\le C r_{x_p}/\sqrt\beta\). The leading direct insertion costs zero by perpendicularity. The other direct terms cost the neighboring link deviations times \(C\|b'\|_\infty\). The frame term costs a path sum bounded by \(C r_{x_p}\|b'\|_\infty\) times the scaled face norm divided by \(\sqrt\beta\). Use \(\|b'\|_\infty\le C\). In the product rule pair this estimate with the other bounded fourth moment and sum the last bound in (6).

For either \(a=b,b'\), the parallel derivative of the original test satisfies
\[
                      \|\partial_a H-c_R\|_4\le CR^4/\beta .       \tag{8}
\]
This is SEED53 (10) using eighth moments for the quadratic deviations. The frame commutator has zero n component. All insertions in (8) are on the original patch. None of these derivative bounds differentiates \(\mathcal D\).

### 4. The two real equations

Fix any bounded **real** Y measurable in the raw distance-d exterior. Both near variations leave Y fixed, so the integration by parts used for (3) applies with this multiplier by Fubini. Use
\[
          C(t)=E[Y\cos(tH)],\qquad G(t)=E[YJ\sin(tH)] ,
                         \qquad 0\le t\le1 .
\]
With \(C(0)=EY\), (6) and integration by parts with b give exactly
\[
 C'(t)+tc_R C(t)
  =-G(t)-E[Y\mathcal D\sin(tH)]
              -t E[Y(\partial_b H-c_R)\cos(tH)].                   \tag{9}
\]
In \(G'(t)\) insert \(H=Z_{b'}+(H-Z_{b'})\). Use the smaller variation on the score term. The result is
\[
 \begin{split}
 G'(t)+tc_R G(t)={}&E[Y J(H-Z_{b'})\cos(tH)]\\
           &+E[Y(\partial_{b'}J)\cos(tH)]\\
           &-t E[Y J(\partial_{b'}H-c_R)\sin(tH)] .                \tag{10}
 \end{split}
\]
The three terms are bounded in absolute value by
\[
 C\|Y\|_2\left[\mathcal E^2+R^5/\beta+\mathcal E R^4/\beta\right]
                \le C'\|Y\|_2\mathcal E^2
\]
in total by (5), (7) and (8). In particular the first estimate pairs two **fourth** norms under the same actual Wilson law. No law with independent patches is used.

Now \(G(0)=0\) identically, regardless of \(E[YJ]\). As \(c_R\ge0\), the forward integrating kernel from u to t is bounded by one. Thus \(|G(t)|\le C\|Y\|_2\mathcal E^2\). Insert this in (9) with the errors of (6) and (8), giving
\[
          |C(t)- e^{-t^2 c_R/2}EY|
                        \le C\|Y\|_2\mathcal E^2 .
\]
Subtract the version for multiplier 1 times \(EY\). At \(t=1\), duality and averaging over n prove (1). The vanishing initial datum in (10) is specific to the odd test on J. A cosine on J would retain its possibly nonzero initial correlation with Y.

### 5. True susceptibility and the absolute retained price

Use the SEED53b grid with spacing h, now denoting grid spacing rather than the cochain. It has \(N=m^3,\ mh\le s/2\), h a multiple of eight, \(D=h/8\ge C_0R\) and the same margin and upper-facet geometry. Use R sufficiently large and \(R^8/s^6+R^4/\sqrt\beta\) sufficiently small for the SEED51 variance lower bound. Take \(h/R\) sufficiently large so \(v\ge v_0>0\) in SEED53b. Write
\[
 X_*=(R/h)^{32},\qquad U_*=R^{32}/s^{24},\qquad
                         Z_*=R^{16}/\beta^2 .
\]
At grid displacement of maximum norm k at least one, reconditioning both scalar probes in their separate larger boxes as in SEED53b (2) gives covariance bounded in modulus by
\(C(X_* k^{-32}+U_*+Z_*)\). The diagonal drift bound uses \(k=1\). Reflection of either probe about its own center is allowed. Thus for the true drift Gram \(\mathcal B\),
\[
 \begin{split}
    \|\mathcal B\|_{\rm op}&\le C[X_*+N(U_*+Z_*)],\\
    \operatorname{tr}\mathcal B^2
                     &\le C[NX_*^2+N^2(U_*+Z_*)^2].               \tag{11}
 \end{split}
\]
The first right side also bounds the axial excess per squared coefficient norm in SEED53b (4), with the exact local diagonal correction and the lower sign retained. This follows by summing the \(O(k^2)\) terms per shell for the even probes over distinct planes only. The second line uses the squared entrywise bound.

For either true endpoint prediction on this whole span at available distances \(k_\pm\ge D\), put \(k_*=\min(k_-,k_+)\). The squared Hilbert–Schmidt cost of each arm on this span is at most
\[
                T_*=CN[(R/k_*)^{32}+U_*+Z_*]/v .                  \tag{12}
\]
Use (1) for each probe and the lower bound \(v I\) for its list Gram. The true product with the span projection W inserted has Hilbert–Schmidt norm at most
\(\min(T_*,\sqrt{\operatorname{tr}\mathcal B^2}/v)\) by (12) and SEED53b (5)–(6). The complete comparison of SEED53b (7)–(8) therefore reads
\[
 \begin{split}
 p={}&\min(T_*,\sqrt{\operatorname{tr}\mathcal B^2}/v)
         +(\eta_-+\eta_+)\sqrt{T_*}+\sqrt N\,\eta_-\eta_+,\\
 G_{\rm sign}\le{}&3\zeta+
  \left(p+\|\sqrt{D_\alpha}(P-W)\sqrt{E_\gamma}\|_{\rm HS}
                    +\rho\sqrt{d_\perp e_\perp}\right)^2\\
       &+\alpha\operatorname{tr}E_{\rm G}
                           +\gamma\operatorname{tr}D_\alpha .     \tag{13}
 \end{split}
\]
Here \(G_{\rm sign}\) is the first-mask selector statistic, distinct from the auxiliary sine function in §4. All errors and filters have exactly the meanings of SEED53b. In particular the two arm approximation errors need separate control.

For an example in the same scale notation as SEED54b, take \(M=\lfloor\beta^{1/12}\rfloor,\ R\asymp M^{1/4},\ h\asymp M^{3/4},\ N\asymp M^{19},\ s\ge4mh,\ k_*\ge M\) with the stated integer and placement conditions. Then \(X_*=O(M^{-16}),\ Z_*=O(M^{-20})\) and \(U_*=o(Z_*)\). The normalized squared prediction operator bound is \(O(M^{-1})\), and the true absolute squared overlap on W is \(O(M^{-2})\) by (11). The coherent price \(NR^8/(\beta M^2)\) in the previous complex estimate is of order \(M^7\). These compare sufficient estimates for different tests. One can use a subgrid when the physical face is larger.

## Not done / not checked

**GAP:** The residual \(NZ_*\) is still extensive at fixed coupling. Even if the tracked cost vanishes at the required arm distances, the complement \(P-W\) in the common interface, the conditional corner, the normalized errors and both spectral tails in (13) remain. Use the actual \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) and issued coupling, cutoff first at fixed outer index and then the same outer returns. No complete first-mask or continuum gap conclusion follows.

## Resume here

The next term in (9) includes the real parallel derivative defect, as well as the second-order color response in (10). Separate its deterministic scalar part before estimating how much the exterior can predict.
