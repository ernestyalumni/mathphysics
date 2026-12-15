# YM-R479c. First large-beta correction to the center stiffness

For every nonempty sector in R479 the central action stiffness
has a first correction at large \(\beta\), in the same unit
generator and edge-square norm:
\[
 \begin{split}
 \lambda_A&=\beta-c_d-\frac1{2d^2}+O_d(\beta^{-1}),\\
 \lambda_B&=\beta-c_d-\frac1{2d(d-1)}+O_d(\beta^{-1}),\\
 \lambda_C&=\beta-c_d-\frac1{2(d-1)^2}+O_d(\beta^{-1}),\\
 c_d&=\frac{3(2d-1)}{4d(d-1)} .
 \end{split}                                                  \tag{1}
\]
For \(d=2\) only the last sector remains, with constant
\(13/8\). The four-dimensional constants are \(15/32\),
\(23/48\), and \(71/144\).

## Hessian of the anchored fluctuation determinant

Anchor one spin using the common left symmetry. For a fixed
cycle source \(\alpha\) of unit generator \(J\) and angle
\(\theta\), the classical minimum and its minimizing spins are
smooth near \(\theta=0\) by R479b. The spin derivative of the
quadratic coupling at the identity has first term proportional
to the divergence of \(\alpha\), hence is zero on the cycle
space. The spin gradient at zero spins is odd in
\(\theta\), so its second derivative is zero. The first and
second derivatives of the minimizing spin coordinates therefore
vanish at zero by the anchored implicit equation. Thus they
do not change the two derivatives below.

In Lie coordinates about the minimum let \(L\) be the
unweighted graph Laplacian and \(L_{\alpha^2}\) the weighted
Laplacian with edge weights \(\alpha_e^2\). Let \(A_\alpha\)
have entries \(\alpha_{uv}\), and \(C_J v=J\times v\).
With one compatible orientation convention the spin Hessian
and its derivatives at flat boundary are
\[
 H(0)=L\otimes I_3,\qquad H'(0)=-A_\alpha\otimes C_J,\qquad
 H''(0)=-L_{\alpha^2}\otimes I_3,
\]
with anchored principal minors understood. To check the
sign-independent prefactors, expand each face penalty to
second order in spin logarithms \(x_u,x_v\). Its quadratic
term is \(\tfrac12\cos(\theta\alpha_e)|x_u-x_v|^2\) plus
an oriented term \(-\sin(\theta\alpha_e)
\langle x_u,J\times x_v\rangle\). The latter contributes
two transpose blocks of opposite sign in the node variables.

Let \(G\) be the inverse anchored Laplacian. The
\(\frac12\log\det H\) contribution to the directional
boundary Hessian is
\[
       -\frac32\operatorname{Tr}(G L_{\alpha^2})
                    +\operatorname{Tr}((G A_\alpha)^2).       \tag{2}
\]
This uses \(\operatorname{Tr}C_J^2=-2\).
For these traces one can use the full Moore–Penrose
inverse. Solving against a sum-zero source by either
inverse changes only an added constant, and both \(A_\alpha\)
and \(L_{\alpha^2}\) kill constants. Every edge of the
graph has the same effective resistance. Its value is
\((2d-1)/(2d(d-1))\), since summing the resistances equals
\(\operatorname{Tr}(G L)=2d-1\). The first term in (2)
therefore gives \(-c_d\|\alpha\|^2\).

## Sector traces and remainder

In the normalized even and odd sign coordinates within each
axis pair, \(A_\alpha\) is
\(2\left(\begin{smallmatrix}A&-B^T\\B&C\end{smallmatrix}\right)\).
The graph Laplacian has eigenvalue \(2d\) on the sum-zero
even axis modes and \(2(d-1)\) on the odd sign modes.
The row-sum conditions remove the global even constant.
Consequently the second trace in (2), divided by the
edge-square norm of the source, is respectively
\[
       -\frac1{2d^2},\qquad
       -\frac1{2d(d-1)},\qquad
       -\frac1{2(d-1)^2}.
\]

The anchored stationary-phase step is a real Laplace
expansion at a fixed finite-dimensional smooth convex
minimum. Center at the minimizing spin as in R479b, and
split with a fixed even cutoff on its centered chart. On
the expanding scaled domain \(y=\sqrt\beta(x-x_*)\),
Taylor expand the centered potential and density in \(y\).
The order-\(\beta^{-1/2}\) terms have odd integrands and
integrate to zero. Gaussian domination controls the
remainders and up to two boundary derivatives because the
centered potential and all parameter derivatives vanish to
quadratic order in \(x-x_*\). Outside a uniformly smaller
chart the centered action has a positive gap in value,
so that integral and its derivatives are exponentially
small. It follows that the anchored prefactor is
\[
 \beta^{-3(2d-1)/2}
       \frac{(2\pi)^{3(2d-1)/2}j(x_*(\theta))}
            {\sqrt{\det H(\theta)}}[1+O_{C^2}(\beta^{-1})] .
\]
The minimizing-spin derivatives at zero give no curvature
contribution from \(j(x_*)\). The classical term contributes
\(\beta\|\alpha\|^2\) because the source is a cycle.
Combining with (2) proves (1).

These coefficients apply to the central integration only.
They can be measured against finite \(\beta\) stiffness
and provide a first perturbative local blocking correction.
They do not describe the coefficient flow on iterated
spatial blocks. Status: author calculation awaiting
independent derivation.
