# YM-R476. A harmonic Schur comparison for one Wilson block

Use the conditional boundary-rooted tree on a block in R475.
Allow the boundary chords to vary as well as the interior chords.
Work on the induced gauge-fixed boundary coordinates. Near the
identity one can integrate the interior on a convex chart centered
at its linear harmonic extension. The restricted effective action
then has Hessian between \(1-\epsilon\) and \(1+\epsilon\) times
the harmonic Schur form, with an explicit \(\epsilon\to0\) on a
mesoscopic logarithmic trajectory.

## A marginal lemma

Let \(Q>0\) on a direct sum of boundary and interior coordinates
\(u,v\), with blocks \(Q_{BB},Q_{BI},Q_{IB},Q_{II}\).
Put
\[
 L=-Q_{II}^{-1}Q_{IB},\qquad S=Q_{BB}-Q_{BI}Q_{II}^{-1}Q_{IB}.
\]
Assume on a convex product domain in \(u,z\), with
\(v=Lu+z\), that the original potential has Hessian
between \((1-\epsilon)\beta Q\) and \((1+\epsilon)\beta Q\).
Integrate over a fixed convex set \(K\) of \(z\) and put
\[
                  F(u)=-\log\int_K e^{-\Phi(u,Lu+z)}\,dz .
\]
The linear change of variables diagonalizes the reference
quadratic form into \(S\) on \(u\) and \(Q_{II}\) on \(z\).
After subtraction of \((1-\epsilon)\beta u^TSu/2\),
the integrand potential is jointly convex in \(u,z\).
Include the convex indicators of the product domain and
apply Prékopa's log-concave marginal theorem. This gives
\(D^2F\ge(1-\epsilon)\beta S\).
Differentiating the fixed-domain integral gives
\[
 D^2F=\mathbb E\Phi_{uu}^{\,\mathrm{shifted}}
           -\operatorname{Cov}(\Phi_u^{\,\mathrm{shifted}})
       \le (1+\epsilon)\beta S.
\]
Use this differentiation on the interior of the boundary
domain, with smooth potential on a neighborhood and
bounded \(K\). The covariance here is positive semidefinite.
The centering \(v=Lu+z\) is needed for the stated upper
comparison. It avoids replacing the harmonic Schur form
with the larger boundary block of the quadratic form.

## Wilson application

Choose the boundary tree and rooted interior columns of R475.
Near the identity the quadratic form on all chord coordinates is
\(Q=d_1^*d_1\) with the tree coordinates fixed at zero. Every
tree loop from a link fills by a list of \(O_d(b^2)\) plaquettes.
For linear variations the circulation is the sum of their curls.
This gives \(\|v_{\rm all}\|_2^2\le C_d b^{d+4}
\|d_1v_{\rm all}\|_2^2\). For fixed boundary variations equal
to zero the sharper R475 estimate yields
\(Q_{II}\ge c_d b^{-3}I\). Positivity of the Schur complement
then gives \(\|L\|_{2\to2}\le C_db^{3/2}\), since
\(L^*Q_{II}L\le Q_{BB}\) and \(\|Q_{BB}\|\) is uniformly
bounded by face incidence.

For boundary link radius \(\rho_B=C_db^2r\), there are
\(O_d(b^{d-1})\) boundary chords. Hence
\(\|Lu\|_\infty\le C_db^{(d+2)/2}\rho_B\).
Choose the shifted interior product domain \(K\) of radius
\(C_db^{(d+6)/2}r\). Enlarge its constant so that every good
completion from R475 at boundary radius \(\rho_B\) satisfies
\(v-Lu\in K\). The resulting link radius is at most
\(\rho_X=C_db^{(d+6)/2}r\). Work where \(\rho_X\) is small.
The Wilson Hessian differs from \(Q\) in norm by at most
\(C_d\rho_X\). This uses the uniform four-link derivatives
and bounded incidence, summed at every face in the block.
The interior Haar logarithm has uniformly bounded Hessian
there. The reference relative error for
\(\Phi=\beta S_{\rm Wilson}-\log J_{\rm interior}\) is thus
\[
       \epsilon\le C_d b^{d+4}(\rho_X+\beta^{-1}).           \tag{1}
\]
No gauge Jacobian other than the product Haar chord density
appears. Haar on the fixed boundary is outside this
conditional integral.

The rooted shift \(L\) acts identically in the three color
coordinates. The domain and potential are invariant under
simultaneous adjoint rotations of all boundary chords.
Consequently \(DF(0)=0\), since there is no invariant
one-coordinate linear form. Integrating the Hessian bounds
on the line from zero to \(u\) compares
\(F(u)-F(0)\) directly to \(\beta u^T S u/2\).

For example, in dimension four take \(r=\beta^{-1/4}\)
and \(b\) of order \(\beta^{1/60}\). The first term
on the right of (1) is \(O(\beta^{-1/30})\) and the
Haar term also tends to zero. R473 bounds the probability
of missing the good block at this scale. The comparison
is for the **restricted** block effective action.
Uniform derivative control of the omitted integrals and
the effect of sewing the boundary actions over repeatedly
coarser scales remain open. In particular the Schur form
on this scale is the harmonic reference, with no asserted
physical screening term.

The two marginal steps are classical log-concavity and
conditional exponential differentiation. The small-field
context is Bałaban's block renormalization. See
Bałaban, Commun. Math. Phys. 99 (1985), 75–102 and 389–434.
Status: author proof conditional on the R475 chart input.
