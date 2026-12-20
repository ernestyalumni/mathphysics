# YM-N35. A tensor certificate for the two-slice weak variance comparison

**Status:** paper derivation, awaiting independent review. Dependency: R552bp
at c151818d2, including its returned run-of-offset criterion. Every statement
below is at a finite regulator or is conditional on a specified uniform error
estimate. The numerical task at the end has no acquired data.

## 1. The positive operator whose upper edge is needed

Use the actual periodic law and the slices of R552bp. Write its period as
\(P\), measure times in units of the aligned stride, and denote its transfer
kernel by \(T_s(x,y)\). Fix \(B=X_0=b\), terminal \(V=X_t\), and ancestors
\(U_j=X_{t-j}\) for \(j=1,2\). Let \(\nu_b,\mu_{j,b}\) be the actual
conditional terminal and ancestor marginals. Define
\[
 L_{j,b}f(u)=E[f(V)\mid B=b,U_j=u],\qquad
 K_{j,b}=L_{j,b}^*L_{j,b}
\]
between the spaces with those marginals. The two arcs of the ordinary
Wilson ring imply conditional Markov factorization given \(b\):
\(L_{2,b}=C_b L_{1,b}\), where \(C_b\) predicts from \(U_1\) given \(U_2\).
In particular \(0\le K_{2,b}\le K_{1,b}\le I\), and both fix constants.

For a proposed \(0<q<1\), put
\[
 M_b=(1+q)K_{1,b}-K_{2,b},\qquad
 Q_b=I-|1\rangle\langle1|,\qquad M_b^0=Q_b M_b Q_b .
\]
Then \(0\le M_b\le(1+q)I\) and the constant eigenvalue equals \(q\).
For \(D_{j,b}(f)=E[{\rm Var}(f(b,V)\mid b,U_j)\mid b]\), exactly
\[
 D_{2,b}(f)-(1+q)D_{1,b}(f)
      =\langle Q_bf,(M_b^0-qI)Q_bf\rangle.                 \tag{1}
\]
Thus any mean upper bound on
\[
 \epsilon(b)=(\|M_b^0\|-q)_+
\]
gives R552bp (1) with defect \(E_B\epsilon(B)\). Indeed
\(\|Q_bf\|^2\le\|f\|_\infty^2\), even if the bounded test depends on
\(b\) and varies with the cutoff. For the positive continuous
finite-regulator Wilson kernel each \(L_{j,b}\) is Hilbert–Schmidt
relative to its actual marginals, so \(K_{j,b}\) and \(M_b\) are trace
class. This follows from strict positivity and continuity of all the
finite-regulator marginals on a compact product of groups. The
resulting bounds need not be uniform in cutoff, period, or spatial size.

## 2. Exact positive-network traces, with the common original period

Use
\[
 Z_b=T_P(b,b),\quad F(y)=T_t(b,y),\quad R(y)=T_{P-t}(y,b),
 \quad A_j(x)=T_{t-j}(b,x),\quad H_j(x)=T_{P-t+j}(x,b),
\]
with each time argument above multiplied by the physical stride when
the kernel uses physical time. The reference in each integration is
product probability Haar. The marginals are
\(\nu_b=FR/Z_b\), \(\mu_{j,b}=A_jH_j/Z_b\). The normalized
joint density with respect to these marginals is
\[
 \ell_j(x,y)=\frac{Z_bT_j(x,y)}{H_j(x)F(y)} .
\]
Consequently the kernel of \(K_{j,b}\) against \(\nu_b\) is
\[
 g_j(y,y')=\frac{Z_b}{F(y)F(y')}
 \int \frac{A_j(x)}{H_j(x)}T_j(x,y)T_j(x,y')\,dx .
\]
For any word \(j_1,\ldots,j_m\) with \(j_i\in\{1,2\}\), including
a one-letter word, the trace is the positive integral
\[
 \begin{split}
 {\rm Tr}\prod_{i=1}^m K_{j_i,b}
   =\int\prod_{i=1}^m
       \frac{R(y_i)}{F(y_i)}
       \frac{A_{j_i}(x_i)}{H_{j_i}(x_i)}
       T_{j_i}(x_i,y_i)T_{j_i}(x_i,y_{i+1})
       \prod_i dx_i\,dy_i,\quad y_{m+1}=y_1 .              \tag{2}
 \end{split}
\]
For \(m=1\) this is the Hilbert–Schmidt norm squared of \(L_{j,b}\).
For \(m\ge2\) it follows by the trace formula for the products of
continuous Hilbert–Schmidt kernels. The \(Z_b\) factors cancel, as
do one of the two \(F\)'s at each \(y_i\). The **outer** average over
the actual pin remains \(Z_b\,db/\int Z_b\,db\).

For any integer \(m\ge2\) let
\[
 c_m=(m-1)^{m-1}/m^m.
\]
For every \(x\ge0\), \((x-q)_+\le c_m q^{1-m}x^m\)
by maximizing \((x-q)/x^m\) on \(x>q\). Hence a sufficient
mean weak-defect estimate is
\[
 E_B\epsilon(B)\le c_m q^{1-m}
      E_B[{\rm Tr} M_B^m-q^m].                            \tag{3}
\]
One can vary \(m\) with the regulator, provided the entire contracted
bound tends to zero in the specified returns. The right side is
a sum of words (2), with coefficient
\((1+q)^{\#1}(-1)^{\#2}\), minus the constant contribution \(q^m\).
No commutation of \(K_1,K_2\) is used. Individual words are
nonnegative as integrals, while the signed sum is nonnegative
by the positive operator \(M^0\). Directed errors on all words and
the outer average must be propagated through the signed sum.
In particular an absolute error \(e\) on each averaged word can
cost as much as \((2+q)^m e\) before the scaling in (3).

A threshold version can be more useful than (3). For \(0<\eta<1\),
\(n\ge1\), define the polynomial
\[
 p_n(x)=x\,{\mathcal T}_n(2x/q-1)^2
\]
where \(\mathcal T_n\) is the Chebyshev polynomial of the first kind.
It is nonnegative on \(x\ge0\), vanishes at zero, and increases
for \(x\ge q\) since \(\mathcal T_n(z)=\cosh(n\,{\rm arcosh}\,z)\)
for \(z\ge1\). Thus
\[
 E_B\epsilon(B)\le\eta+
  \frac{(1+q) E_B[{\rm Tr}\,p_n(M_B)-p_n(q)]}{p_n(q+\eta)} .          \tag{4}
\]
Indeed when the top centered eigenvalue is below \(q+\eta\)
the first term suffices; otherwise that eigenvalue contributes
at least \(p_n(q+\eta)\) to a nonnegative trace. The factor
\(1+q\) bounds the excess. Trace polynomial terms again require
directed signed enclosures. Neither (3) nor (4) is an estimate of
a different-period thermal trace, nor does a finite value of one
of them settle the physical returned bound.

## 3. A finite-tag certificate with an explicit omitted-state charge

At each \(b\) choose a finite terminal partition \(V\mapsto A\).
Drop bins of zero conditional mass; write \(w_l=\nu_b(A=l)>0\).
Let \(P_A\) be the orthogonal projection onto terminal tag functions,
including the constant. Its orthonormal basis is
\(e_l=1_{\{A=l\}}/\sqrt{w_l}\). With
\(p_{j,l}(x)=\Pr(A=l\mid b,U_j=x)\), the exact finite matrices are
\[
 G_j(l,k)=\int\frac{p_{j,l}(x)p_{j,k}(x)}{\sqrt{w_lw_k}}\,
                                 d\mu_{j,b}(x).            \tag{5}
\]
They are positive semidefinite and fix the vector
\((\sqrt{w_l})_l\). Set
\(\alpha_b=\|[(1+q)G_1-G_2]_{\sqrt w^\perp}\|\), taking zero
when the centered tag space is empty. This centered matrix is
positive semidefinite by (1). Define the nonnegative missing
charge
\[
 u_b={\rm Tr}K_{1,b}-{\rm Tr} G_1
  =\int\|(I-P_A)\ell_1(x,\cdot)\|_{\nu_b}^2\,d\mu_{1,b}(x).
                                                               \tag{6}
\]
Equation (6) follows by the orthogonal decomposition of the
Hilbert–Schmidt kernel of \(L_1\). Its right-hand representation
allows a direct squared-residual contraction in place of a
difference of nearly equal traces.

For any unit centered terminal vector \(f=f_A+f_\perp\), the
positive square root of \(M_b^0\), the triangle inequality, and
\(0\le M_b\le(1+q)K_{1,b}\) give
\[
 \langle f,M_b^0 f\rangle
 \le(\sqrt{\alpha_b}\|f_A\|
             +\sqrt{(1+q)u_b}\|f_\perp\|)^2
 \le\alpha_b+(1+q)u_b.
\]
Here the norm of the omitted positive block of \(K_1\) is at most
its trace \(u_b\). We obtain the second certificate
\[
 E_B\epsilon(B)\le E_B(\alpha_B+(1+q)u_B-q)_+.              \tag{7}
\]
Only one positive missing-state trace is needed in addition to
the two finite-tag matrices. This is an actual marginal-norm
orthogonal compression, not an arbitrary tensor singular value
cut in an unweighted basis. In particular any auxiliary truncation
used to approximate the probabilities inside (5) or widths in
(6) needs its own error enclosure. Equation (7) remains valid for
any orthogonal finite projection containing the constant, with
the analogous matrix elements and missing trace.

## 4. Tensorization avoids an extensive trace charge under a product law

Suppose, separately, that at a pin \(b\) the sequence of three
slices is a product over groups of coordinates, each with the
two prediction operators above. Assume a common \(q_0\in(0,1)\)
and local defects \(d_i(b)\ge0\) such that
\[
 I-K_{2,i}\le(1+q_0)(I-K_{1,i})+d_i(b)I.
\]
Then \(K_j=\bigotimes_i K_{j,i}\) on the product marginal spaces.
The identity
\[
 I-\bigotimes_i C_i
 =\sum_i C_1\otimes\cdots\otimes C_{i-1}
                  \otimes(I-C_i)\otimes I\otimes\cdots\otimes I
\]
for any sequence of operators on separate factors, together
with \(0\le K_{2,i}\le K_{1,i}\le I\), proves
\[
 I-K_2\le(1+q_0)(I-K_1)+\sum_i d_i(b)\,I.                 \tag{8}
\]
For each positive summand, replace the earlier \(K_2\) factors
by their larger \(K_1\) counterparts after applying the local
inequality. The proof is valid even when the two local operators
do not commute. Thus the zero-defect comparison tensorizes
without an exponential state-count or trace factor.

There is a robust extension for bounded tests if a positive
product-reference path law can be constructed. Let \(P_*\)
be the actual joint law of \((B,U_2,U_1,V)\) and \(Q_*\) a
trial law on the same coordinates; neither is the operator
\(Q_b\) above. Suppose \(Q_*\) satisfies the integrated
comparison with \(q_0\) and additive defect \(\delta_0 \|f\|_\infty^2\),
for instance by (8) with mean sum of group defects. Let
\(H=\|\sqrt{dP_*}-\sqrt{dQ_*}\|_2\), using a common dominating
measure. For \(f\) with \(|f|\le M\), the Bayes variance is
the squared minimal residual norm over predictors from
\((B,U_j)\). The minimizer under either law can be chosen
with modulus at most \(M\) by conditional expectation.
It follows by testing the other law's predictor that
\[
 |\sqrt{D_j(P_*,f)}-\sqrt{D_j(Q_*,f)}|\le 2M H.
\]
Hence with \(A_0=\sqrt{1+q_0}\),
\[
 \sqrt{D_2(P_*,f)}\le
 A_0\sqrt{D_1(P_*,f)}
     + M[(2+2A_0)H+\sqrt{\delta_0}] .
\]
For any \(q_0<q<1\), the weighted quadratic inequality yields
\[
 D_2(P_*,f)\le(1+q)D_1(P_*,f)
 +M^2\,\frac{1+q}{q-q_0}
          [(2+2A_0)H+\sqrt{\delta_0}]^2 .                 \tag{9}
\]
This uses a globally normalized positive trial law and accounts
for its pin distribution as well. An upper bound on
\(D(P_*\Vert Q_*)\) bounds \(H^2\) by Jensen applied to
the affinity. For a trial with the actual pin marginal,
\(H^2\) is the average of the conditional squared Hellinger
distances. In particular no inverse of the minimum pin
density enters (9). An entropy or Hellinger bound per site
alone does not imply the required total error. The product
reference and its vanishing error are additional hypotheses.

## 5. Controls and sharp limitations

For a stationary reversible binary Markov chain with transition
\(\Pr(y\mid x)=(1+rxy)/2\), \(x,y\in\{-1,1\}\), first drop the
early pin and closing arc for this elementary test. On the
sign eigenfunction, \(K_j\) has eigenvalue \(r^{2j}\). At
\(q=1/2,r=1/2\), the centered \(M\) eigenvalue is \(5/16\).
For \(N\) independent copies the exact inequality has zero
defect by (8), but the centered moment in (3), divided by
\(q^m\), is at least \(N(5/8)^m\) due to its one-site modes.
A dimension-independent bound from a fixed global moment
order therefore fails even in a perfectly tensorizing law.
At \(r^2=q\), this normalized moment contribution is at
least \(N\) for every order, despite zero actual defect.
The slack and the structural certificate matter.

At the rational value \(r=3/4\), the single sign eigenvalue
of \(M\) for the same \(q\) is \(135/256\), giving a
positive defect \(7/256\). Combine one such coordinate
independently with a coordinate of \(r=1/2\), and tag only
the latter. The finite matrix sees \(5/16\); the omitted
soft sign still has \(135/256\). Thus passing only the
retained matrix without (6) cannot certify (1).

A literal finite-period two-state test can also be made
with transition \(T_s(x,y)=(1+r^s xy)/2\) with counting
measure and condition on \(B=b\) at period \(P>t>2\).
The terminal and ancestor are each binary. For \(s<t\)
their means and raw mixed moment are
\[
 m_s=b\frac{r^s+r^{P-s}}{1+r^P},\qquad
 E[X_s X_t\mid b]=\frac{r^{t-s}+r^{P-t+s}}{1+r^P}.
\]
These follow by multiplying the cyclic binary transitions;
the mixed moment is independent of \(b\) by simultaneous
sign reversal. Each centered \(K_j\) is a scalar
\[
 k_j=\frac{(E[X_{t-j}X_t\mid b]-m_{t-j}m_t)^2}
              {(1-m_{t-j}^2)(1-m_t^2)}.
\]
It provides exact rational fixtures for (2), (3), (5), and
(7) without replacing the return arc. As \(t,P-t\to\infty\)
at fixed \(r\in(0,1)\), \(k_j\to r^{2j}\), recovering
the preceding two controls. Independent products of the
literal periodic fixture at the same \(b\) test (8).

## 6. Registered-work proposal for the weekend

This proposal requires an independent source and preregistration
before acquisition. Start with the rational binary ring above,
then the existing positive Z2 finite spatial transfer, before
ordinary SU(2) character/positive-factor tensors. For the binary
ring use \(q=1/2\), \(r=1/2,3/4\), periods 12, 24, and
48 with \(t=P/3\) (all integral). Compute \(K_1,K_2\)
directly from conditional probabilities and independently by
the replica network (2). At small sizes compare the full
centered eigenvalues to (3) at \(m=2,4,8\) and (7)
for full, one-coordinate, and constant tags. Include a
product of a deliberately omitted slow coordinate and fast
coordinates. Require exact rational agreement of the traces,
PSD checks by direct algebra, and the documented positive
defect in the sufficiently late soft fixture. A fixed moment
bound may fail as the number of product coordinates grows;
(8) must retain the certified direct zero-defect cases.

For a tensor implementation, retain positive factors and
gauge-projected invariant tags on actual slices. Stage the
two positive ancestral kernels and the actual return kernel.
Use a streamed word contraction or local block certificates
with (8)–(9), and a separate normalized reciprocal/floor
enclosure for \(F,H_j\) where needed. Start with tiny Z2 full
matrices to compare trace words and tagged residuals before
any continuous spin cutoff. A signed tensor output, uncovered
normalization defect, unresolved tail, or uncontrolled
conditioning denominator is an unresolved case. An independent
model-family reader and directed arithmetic are required
before any claim of a certified finite upper bound.

## Claim boundary and next target

The comparison (1) of R552bp has been reduced to computable
positive-operator upper certificates, with a tensorization
alternative and a bounded-test stability estimate.
The analysis uses elementary conditional expectation,
Hilbert–Schmidt trace identities, and operator order;
no novelty assertion is made about these tools. The exact
Wilson kernel setup and return requirement are from R552bp
and R552bo; the information-reconstruction concern is also
present in R13 and R331.

No estimate of (3), (7), or (9) uniformly in the ordinary
four-dimensional SU(2) physical tuning has been proved.
The hard step is a successful reference construction or a
certified omitted-state bound at an aligned physical stride
with the weak defect required throughout the returned runs.
Only then would the R552bp implication exclude a
positive-energy interval; its distinct zero-energy and
continuum-construction issues retain their earlier scope.
