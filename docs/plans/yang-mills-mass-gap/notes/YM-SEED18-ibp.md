# YM-SEED18. A constrained Wilson divergence test for propagation through the annuli

## Result

Keep the two actual labels and the full physical separation of SEED16 (15). For its middle term \(\mathcal M=I(\bar X;Y\mid\bar Y)\) we propagate **one normalized prediction** from each inward skin to the next. The precision and observation history are held fixed on every path. The decrease in its integrated squared norm equals a conditional information difference. It is the supremum of a quadratic expression in divergences taken **only on the earlier separating skin**, using the true marginal score on that skin. Local Wilson forces and conditionally independent completions give the expression without a fitted likelihood. The projection onto the two skin readings in this calculation is essential.

For the SEED14 grids let \(B_*=b\log(2b)\). In the SEED15 starting window a sufficient test is to certify loss at least \(7/8\) of the remaining squared norm per doubling, allowing additive shortfalls with vanishing weighted sum in (14). Then
\[
   \mathcal M \le O\left(\frac{B_*}{H+B_*}\right)+o(1).
\]
In particular \(B_*=o(H)\) suffices under that test. This statement uses the surface estimate once. The factor \(7/8\) is a sufficient hypothesis beyond the starting window. We do not prove it there.

Section 6 gives a limitation in the actual Wilson law. Before doubling, divergences supported in a strip of width \(o(h)\) around a skin at a growing microscopic distance h can certify at most a vanishing fraction, even with nonlocal coefficients, if the corresponding nearer fixed separator is respected. Section 7 gives a finite trial space and the Gaussian calibration. SEED18b treats a first doubling at fixed b.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for the earlier Wilson estimates, in particular the SEED4 and R161b inputs to SEED15. The identities below for a given finite law do not use weak-coupling asymptotics. Three parallel same-family readers contributed the marginal divergence, strip test and Gaussian calibration. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 3c29950c9:"$N/YM-SEED17-residual.md" | grep -n '^###'
git show 3c29950c9:"$N/YM-SEED15-walls.md" | grep -n '^###'
git show 3c29950c9:"$N/YM-SEED14-late.md" | grep -n '^###'
~~~

### 1. A single replacement experiment with the labels retained

Use the ordinary periodic SU(2) probability law with density proportional to \(\exp(-\beta\mathcal A)\) against product probability Haar on positive links, where
\(\mathcal A=\sum_f(1-\operatorname{ReTr}U_f/2)\) and the sides are \(4s,8s,8s,8s\). Use all links anchored on the one-anchor boundary of \([-k,s-1+k]^4\) for \(\partial_k\). Put
\[
 i=\lfloor s/4\rfloor,\quad j=\lceil3s/4\rceil,\quad
 D=j-i,\quad X=\partial_i,\quad Y=\partial_j,\quad
 \bar X=(B_X,A),\quad \bar Y=(B_Y,C).
\]
Take the actual early lists of SEED14 and the original fixed rounded labels \(A(X),C(Y)\) of SEED12 §5. Only the terminal projection needs \(B_X,A\). Let U be the vector of m remaining **raw** Y links in real unit quaternion coordinates. Given \(\bar Y\), U completes Y. If the list is empty the cost is zero.

Here is the new history law. Instead of a pair of moving coordinates in SEED17 §3, observe **all** m holes simultaneously:
\[
        Z_t=\sqrt t\,U+G,\qquad
        \mathcal D=(t,B_Y,C,Z_t),\qquad 0\le t\le T,
\]
where G is an independent standard real Gaussian vector. All expectations at t use this joint experiment. At the given exact \(B_Y\) and C, and observation z, the law has weight
\[
       \mathbf1_{\{C(Y)=C\}}\,
       \exp[-\beta\mathcal A+\sqrt t\,z\cdot U]                     \tag{1}
\]
on the unpinned links, with the given prefix substituted. The repeated C in the indicator means the recorded label. The term \(-t|U|^2/2=-tm/2\) is constant. At an additional skin reading use ordinary conditioning in (1). No label is removed when summing node contributions. No leading bits or previous noisy pins from the other experiment remain.

For \(2\le h<D\) write \(R_h=\partial_{j-h}\) and take \(R_D=\bar X\). For the variant with a full terminal reading use \(R_D=X\) throughout. If \(h<l\le D\), U and \(R_l\) are independent given \((\mathcal D,R_h)\) by the one-anchor separation. All the new data of (1) are on the Y side. At the last step \(\bar X\) is a function of the full X. This does not require \(\bar X\) to shield anything.

At fixed \(\mathcal D\) set
\[
 \mu=E[U\mid\mathcal D],\qquad \sigma^2=E[|U-\mu|^2\mid\mathcal D],
 \quad V=(U-\mu)/\sigma,\quad F_h=E[V\mid\mathcal D,R_h].
\]
Use zero where \(\sigma=0\). Use brackets for integration with the common measure
\[
       [g]=\tfrac12\int_0^T E[\sigma^2 g]\,dt,\qquad
       W_h=[|F_h|^2].
\]
The pointwise normalization bounds \(E[|F_h|^2\mid\mathcal D]\) by one. The weight restores the information units. For the raw formulation below one may cancel the scale explicitly.

The Gaussian information derivative, as in SEED17 §3, gives
\[
 \begin{split}
 W_h&=I(R_h;Z_T\mid\bar Y),\\
 E[F_h\mid\mathcal D,R_l]&=F_l,\\
 W_h-W_l&=[|F_h-F_l|^2]=I(R_h;Z_T\mid\bar Y,R_l).                   \tag{2}
 \end{split}
\]
In the last equality use independence of \(Z_T\) and \(R_l\) given \(\bar Y,R_h\). Thus the norms telescope even though the individual skin sigma-fields are not nested. At every h we have
\[
 0\le I(R_h;Y\mid\bar Y)-W_h\le 9\beta m/T.                         \tag{3}
\]
Indeed the difference is \(I(R_h;U\mid B_Y,C,Z_T)\). Drop C **once for that entire tail** by the identity
\[
 I(R_h;U\mid B_Y,Z_T)
     =I(R_h;C\mid B_Y,Z_T)+I(R_h;U\mid B_Y,C,Z_T).
\]
Apply SEED17 (5) to the left side. The terminal reading uses A as given, a function of complementary links. In a propagation bound only the terminal error will need to be added. We may also take \(T=\infty\) by monotone convergence of the squared integrals, with \(W_h=I(R_h;Y\mid\bar Y)\). No entropy of a noiseless observation relative to itself is involved.

### 2. Divergence on one interior skin

Fix \(h<l\) and write \(R=R_h,\ S=R_l\). At fixed \(\mathcal D,S\) let \(\rho\) be the conditional density of R against product probability Haar. On each SU(2) factor use the unit round metric and an orthonormal left-invariant frame. Gradients and divergences refer to these factors. Define the full local score
\[
               K_R=-\beta\nabla_R\mathcal A .
\]
It is the tangent part of the six-staple force at each link. For almost all fixed data,
\[
        \rho>0,\qquad \rho\in C^\infty,\qquad
        \nabla_R\log\rho=E[K_R\mid\mathcal D,R,S].                  \tag{4}
\]
To verify this, disintegrate the independent reference links off R according to the exact endpoint pins, including the available labels, before applying the bounded positive weight in (1) at the fixed z. The integration domain of this reference conditional law is independent of R. In particular the indicator of a rounded bin has zero R derivative. Differentiation of the smooth positive Wilson integrand under this integral proves (4). This argument would not justify a gradient on the Y links used to define C.

Take a matrix field v with one tangent vector on R for each real output coordinate of V. It is smooth in R and may depend measurably on \(\mathcal D,S\). In all formulas below require the indicated products to be integrable, initially taking finite sums of smooth fields with bounded coefficients, cut off in t and z. Define divergences row by row:
\[
 \begin{split}
  L(v)&=\operatorname{div}_R v+v K_R,\\
  P(v)&=E[L(v)\mid\mathcal D,R,S]
       =\rho^{-1}\operatorname{div}_R(\rho v).
 \end{split}                                                        \tag{5}
\]
The divergence theorem on the compact product gives \(E[P(v)\mid\mathcal D,S]=0\). In particular
\[
 \begin{split}
  \mathcal B_{h,l}(v)
     &=2[V\cdot P(v)]-[|P(v)|^2]\\
     &=W_h-W_l-[\,|F_h-F_l-P(v)|^2\,],\\
  W_h-W_l&=\sup_v\mathcal B_{h,l}(v).                               \tag{6}
 \end{split}
\]
The first equality of the second line uses \(E[V\mid\mathcal D,R,S]=F_h\) and the zero conditional mean. For the supremum, any square-integrable function orthogonal to all marginal divergences has zero weak R gradient for almost every \((\mathcal D,S)\). To see this localize the coefficients in those parameters, take a countable smooth dense family on the compact group, then use that multiplication by each fixed smooth positive \(\rho\) is invertible on smooth fields. Orthogonality reduces to annihilating all ordinary divergences. Connectedness of the product of spheres forces this function to be constant in R. Thus the closure is exactly the space centered given \(\mathcal D,S\). This includes \(F_h-F_l\). For infinite T use bounded t intervals and density in the integrated squared norm. No uniform lower bound on \(\rho\) is used.

**Evaluation with two completions.** Given one common \(\mathcal D,R,S\), draw two independent completions indexed by 1 and 2, keeping the data fixed. Then
\[
      \mathcal B_{h,l}(v)=[\,2 V_1\cdot L_2(v)-L_1(v)\cdot L_2(v)\,].
                                                                    \tag{7}
\]
One can eliminate both \(\mu\) and \(\sigma\) by taking \(v=w/\sigma\) on positive variance and using zero otherwise. The right side is then the integral with measure \(dt/2\) of \(E[2U_1\cdot L_2(w)-L_1(w)\cdot L_2(w)]\) on those histories. The centering term integrates to zero by (5). Conversely bounded cutoffs of the normalized trials are approximated in this raw form since \(\sigma\) depends only on the history. Formula (7) uses conditionally independent fields. Replacing the first two-copy product by \(V_1\cdot L_1(v)\) gives zero after integration by parts on R with U fixed. That substitution can erase the entire witness.

### 3. A test field chosen without the farther reading

Now restrict the coefficients of v to depend on \(\mathcal D,R\) alone. Put
\[
 k=E[K_R\mid\mathcal D,R],\quad
 k_l=E[K_R\mid\mathcal D,R,S],\qquad
 A(v)=\operatorname{div}_R v+v k .
\]
Here \(A(v)\) is an operator, distinct from the label A. Since \(E[k_l-k\mid\mathcal D,R]=0\), completing the square gives the following bound on the **survivor**:
\[
 \begin{split}
 W_l\ \le\ W_h-\mathcal B_{h,l}(v)
    &=[\,|F_h-A(v)|^2\,]+[\,|v(k_l-k)|^2\,],\\
 W_h-\mathcal B_{h,l}(v)-W_l
    &=[\,|F_h-F_l-P(v)|^2\,].                                      \tag{8}
 \end{split}
\]
The second price in the first line is a response across the annulus from R to S. In the score difference all contributions of plaquettes entirely determined by R cancel. So do the expected scores from the Y side. Indeed at fixed R the free variables split into the two sides by the anchor rule. The Y likelihood and pins only affect that side, and S only affects the other. Thus in \(k_l-k\) it suffices to retain the part of \(K_R\) from faces reaching the S side. If a complete separator J is inserted strictly between R and S, the same squared response with J in place of S is an upper bound by conditional Jensen. This follows by conditioning the J response on \(\mathcal D,R,S\), since the local force at R reads at most the first inward layer. No uniform score comparison is asserted.

An integration by parts expression for the linear term in (6) is
\[
   [V\cdot P(v)]
        =-[v:\nabla_R F_h]
        =-[v:\operatorname{Cov}(V,K_R\mid\mathcal D,R)] .           \tag{9}
\]
The colon denotes the Euclidean matrix pairing in the chosen frames. For the first equality condition on \(\mathcal D,R,S\), then integrate using (4). For the second differentiate the R-dependent conditional mean under (1) with S absent. V itself is constant as a function of R at fixed remaining links and history. The covariance uses only the force on the Y side, by conditional independence. Hence the test couples two different conditional responses. In particular the direction selected from the Y side cannot be treated as an independent random direction in estimating the S-side price.

### 4. Finite certificates and a local Wilson bound

For any predetermined finite list \(v_a\) at this step define
\[
 G_{ab}=[P(v_a)\cdot P(v_b)],\qquad c_a=[V\cdot P(v_a)] .
\]
These quantities use the forks of (7), or (9) for the linear term. The best decrement on the span is
\[
                   c^\mathsf{T}G^\dagger c\ \le\ W_h-W_l.           \tag{10}
\]
Indeed \(G\succeq0\), its kernel annihilates c by Cauchy, and the quadratic is maximized at \(G^\dagger c\). Any fixed trial also gives a lower bound, without matrix inversion. For example, on bounded t intervals use left-invariant coordinate vectors times polynomials in the real quaternion coordinates of R and the fixed raw readings, with simple coefficients on label and observation bins. These are admissible, and refining the bins and increasing degrees permits the dense class in §2. For the R dependence smooth functions extend to smooth functions in a neighborhood of the embedded compact product and admit polynomial approximation with first derivatives on a box, for example by tensor Bernstein polynomials on a smooth compactly supported extension. At each fixed finite lattice the score has bounded norm. This gives density of the projected divergences in the indicated squared norm. Equation (10) itself requires no completeness assertion.

Here is a more local lower estimate that does not require the projected quadratic term. Split the R links into eight classes by direction and the parity of the sum of the three orthogonal anchor coordinates. No two links in a class share a plaquette, including at the periodic seams. For a class J let \(\mathcal K_J\) contain \(\mathcal D\) and all links outside J. For each \(e\in J\) let \(\nabla_e\) be the three derivatives in the invariant frame. At \(\beta>0\),
\[
 W_h-W_l\ \ge\
 \frac1{48\beta}\sum_{J}\sum_{e\in J}
       [\,\|E[\nabla_e F_h\mid\mathcal K_J]\|_{\rm HS}^2\,].         \tag{11}
\]
To prove this, S is fixed by \(\mathcal K_J\), and the free J links have independent spherical tilts \(\exp(\beta b_e\cdot U_e)\) with \(|b_e|\le6\). In this paragraph \(b_e\) is a staple vector. Conditional scores have zero mean, with covariance at most \(6\beta I_3\). In fact any invariant unit derivative moves a quaternion along a unit-speed great circle. A second derivative of the log tilt along this circle is \(-\beta b_e\cdot U_e\). Integrating by parts gives the squared score mean in that direction at most \(6\beta\). Different links have orthogonal scores. The covariance of \(F_h-F_l\) with each score is minus the conditional mean derivative of \(F_h\). Project onto these orthogonal score spaces conditionally, integrate and average the eight bounds. This proves (11). Equivalently it uses full divergences before the marginal projection, with the same linear term and a larger quadratic price. The conditional expectation on the right can be weakened further by projecting onto \(\mathcal D\) and the R links outside J. Unlike (10), (11) is not claimed sharp.

### 5. Accumulating the decrements

Use \(h_0=H,\ h_{q+1}=2h_q\) through the largest such \(h_K<D\). Thus \(D/2\le h_K<D\). The final prediction onto \(\bar X\) can be left as a contraction or given its own certificate (6). For each doubling choose a valid lower bound \(B_q\) on \(W_{h_q}-W_{h_{q+1}}\), for example (10). If
\[
            B_q\ge \tfrac78 W_{h_q}-e_q,\qquad e_q\ge0,            \tag{12}
\]
then by induction and (3),
\[
 \begin{split}
 \mathcal M &\le W_{h_K}+9\beta m/T\\
    &\le (H/h_K)^3 W_H+
          \sum_{q<K}(h_{q+1}/h_K)^3 e_q+9\beta m/T .              \tag{13}
 \end{split}
\]
The exact information at the terminal step is \(I(\bar X;Y\mid B_Y,C)\), not a prediction onto \(B_X\) alone. The factor \(1/8\) concerns a **squared** norm. The test needs only the integrated bounds, without a worst-history contraction.

For the starting bound take \(R_{\rm tile}=H^{10},\ S_{\rm rim}=H^9,\ 2\le b\le H,\ s\ge(10R_{\rm tile})^4,\ \beta\ge(10R_{\rm tile})^{80}\), as in SEED15. The inward estimate there without its opposite pin gives
\[
 W_H\le I(R_H;Y\mid B_Y,C)\le I(R_H;Y\mid B_Y)
                    \le C_0 (s/H)^3\frac{B_*}{H+B_*}.
\]
The middle inequality drops C once from that full starting information using
\(I(R_H;Y\mid B_Y)=I(R_H;C\mid B_Y)+I(R_H;Y\mid B_Y,C)\).
The propagated predictions in (12) retain C. With \(h_K\ge s/4\), sufficient conditions for \(\mathcal M=o(1)\) are
\[
 \frac{B_*}H\longrightarrow0,\qquad
 \sum_{q<K}(h_{q+1}/s)^3 e_q\longrightarrow0,\qquad
                       \beta m/T\longrightarrow0 .                \tag{14}
\]
One may take \(T=\infty\), or for example \(T=s(1+\beta m)\). There is no accumulated endpoint charge and no factor counting the number of annuli in the initial bound. For a fixed allocation the finite bound (13) can instead be tested directly.

A version that relaxes the per-step fraction uses \(B_q\ge(1-\lambda_q)W_{h_q}-e_q\) with \(\lambda_q\ge0\). Replace the leading factor in (13) by \(\prod_{q<K}\lambda_q\) and each error coefficient by \(\prod_{q<j<K}\lambda_j\). Uniformly bounded sums of \((\log(8\lambda_q))_+\) suffice for the same implications, taking the positive part to be zero at \(\lambda_q=0\). This is a condition on the propagated directions at the actual widths.

### 6. A strip too thin to certify a doubling

Consider a certificate Z of mean zero given \((\mathcal D,S)\) in the same units as \(F_h\), using the lower bound \(2[F_h\cdot Z]-[|Z|^2]\). Suppose also
\(E[Z\mid\mathcal D,R_{h+w}]=0\)
for an intermediate skin with \(0<w<h\). Then
\[
         2[F_h\cdot Z]-[|Z|^2]\le W_h-W_{h+w}.                      \tag{15}
\]
Subtract \(F_{h+w}\) in the linear term and complete the square. The extra centering holds, for example, for a full weighted divergence supported on links strictly before \(R_{h+w}\), leaving Y fixed, even if its coefficients read links outside the strip. Integrate by parts at fixed remaining links. Use the linear term with \(F_h\) as written, since replacing it by the source V in a full unprojected divergence is invalid. The projected \(P(v)\) in (5) need **not** preserve this additional centering. Its quadratic price uses completions all the way to S.

For a quantitative check choose fixed \(b\ge2\), even H, \(h=H/2\), \(w=o(H)\) and \(T=\infty\) in (1)–(2). In the stated starting window SEED15 (2),(3) gives, without its opposite label,
\[
 I(R_h;Y\mid B_Y)\asymp_b s^3/h^4,\qquad
 I(R_h;Y\mid B_Y)-I(R_{h+w};Y\mid B_Y)\le C_b w s^3/h^5 .
\]
Restoring the own-side C changes each level by at most \(\mathsf H(C)\), uniformly bounded. Hence (15) pays at most \(O_b(w/h)+o(1)\) of \(W_h\). This rules out a fixed positive fraction from that centered class in the microscopic check. It does not bound all projected certificates.

### 7. Exact Gaussian calibration

Use one color in the infinite-normal open tangent tile of SEED15 §§2–3. In this calibration use the wall data without an added nonlinear label. In a fixed linear tree frame let w be the remaining hole coordinates, J their injection, \(\Pi\) the transverse projection and \(f=2\sinh\omega\) the infinite-line precision. Given the walls, the w precision is \(Q=J^*\Pi f\Pi J\). Observe \(z=\sqrt t\,w+G\). The transverse potential at h, denoted y, has conditional law given w with mean \(A_h w\) plus a known shift and covariance \(R_h^0\), where
\[
       A_h=e^{-h\omega}\Pi J,\qquad R_h^0=f^{-1}(1-e^{-2h\omega}).
\]
These formulas use the full translated plane on the prediction side. All covariances act on the nondegenerate transverse space. Set
\[
 Q_h=Q+A_h^*(R_h^0)^{-1}A_h,\quad
 C_t=(Q+tI)^{-1},\quad
 D_h=(Q_h+tI)^{-1}A_h^*(R_h^0)^{-1}.
\]
In raw units the centered prediction at h is \(D_h(y-E[y\mid\mathcal D])\). Its mean squared norm is
\(\operatorname{tr}[C_t-(Q_h+tI)^{-1}]\).
Thus at infinite T, summing the three colors gives \((3/2)\log\det(Q_h Q^{-1})=n(h)\) of SEED15 (5).

Given also the plane at \(l>h\), write \(\Gamma\) for the conditional covariance of y. It is positive definite and independent of the values of y and the terminal reading. In Euclidean coordinates take the constant field matrix \(v=-D_h\Gamma\) in raw units. Its marginal divergence is exactly
\[
                   D_h(y-E[y\mid\mathcal D,R_l]).
\]
This is the raw decrement vector by the Markov property. Thus even the class (8) chosen without the farther reading attains the full loss in this model. For another constant matrix \(v'\), the exact squared price of the miss at this t in raw units is
\(\operatorname{tr}[(v'-v)\Gamma^{-1}(v'-v)^*]\).
Integrate with \(dt/2\) and include all colors for the corresponding shortfall in (6). The constant trial here is a property of the linear model. In the Wilson theory the marginal score in (5) remains nonlinear and the trial must respect the group geometry.

## Not done / not checked

**GAP:** Equation (12), or a product alternative with controlled shortfalls, is still needed beyond the starting window. The exact supremum in (6) does not bound the rate. A sequence of tests with verified values under the true marginal law would be one way to supply it. The Gaussian calculation verifies normalization and the role of the projection, with no infrared extrapolation.

For the physical application retain \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), the same coupling and the exact issued fit where required. At each index keep the same X, Y, wall masks, labels and history law from the initial bound through the terminal prediction. Equations (13)–(14) apply in the prescribed joint order, for instance eventual cutoff success at frequently returned outer indices. The other terms of SEED16 (15), the coarse table, remaining masks and matching, parity, reconstruction and divergence requirements are separate. No continuum conclusion follows.

## Resume here

The field chosen without S in (8) gives two distinct estimates to pursue. Approximate the normalized prediction by a marginal divergence on R. Then bound the additional price of the inward score difference acting on that particular field. Keeping the two prices on the same trial avoids a worst-direction assumption. An apparent cancellation obtained by using one completion instead of two in (7) would fail this check.
