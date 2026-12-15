# YM-R519. Uniform local Gaussian comparison at small coarse curvature

Use the constrained saddle of R516 and the exact conditional moment
estimate of R518. The entire coarse background may be noncommuting
with arbitrary holonomy, provided its plaquette curvature is
uniformly small. For every fixed-degree polynomial of the scaled
centered logs on a fixed finite support, its exact fixed-\(W\)
expectation differs by \(O(\beta^{-1/2})\) from that of the Gaussian
with the stationary Hessian covariance. Constants are uniform in
volume and mark positions.

## 1. Weighted moments inside a chart

Let \(Q\) be a free-link region. Hold its interaction boundary inside
radius-\(r_0\) logarithm balls in the moving frame of R516, and restrict
the \(Q\) variables to the same balls. Use the R501 convex-wall
extension. At zero boundary interpolate between the exact energy
plus negative log Haar and the centered quadratic. Both extensions
may include the same walls. The scaled potentials \(V_s\) have Hessian
at least \(m\beta I\) and off-diagonal block row and column sums at
most \(C\beta\), uniformly in wall strength and region. The same
statement applies to the exact nonzero-boundary potential.

For a fixed-size set \(J\), take \(w_e=\exp[-\alpha d(e,J)]\)
and \(L(y)=\sum_e w_e|y_e|^2\). Then \(\sum_e w_e\le C_J\).
At small enough \(\alpha\), similarity of the Hessian by the
diagonal with entries \(\sqrt{w_e}\) differs from the unweighted
Hessian by at most \(m\beta/2\) in norm by finite range. Integrate
the Hessian from zero and bound the linear term by Young's inequality:
\[
 \sum_e w_e y_e\cdot\nabla_e V_s(y)
 \ge c\beta L(y)-C\beta^{-1}\sum_e w_e|\nabla_e V_s(0)|^2 .
\]
The last term is zero for zero boundary. For nonzero boundary it is
at most \(C_J\beta(1+R)^d e^{-\alpha(R-C_d)}\) when \(Q\) is the
radius-\(R\) neighborhood of \(J\). The gradient at zero is supported
only on its interaction boundary layer and bounded by \(C\beta\)
per affected link. Choose \(R\) a sufficiently large constant times
\(\log(2+\beta)\). An empty boundary also gives zero.

At finite wall strength integrate the divergence of
\((w_e y_e)_e\exp(tL)\) against the extended density. For
\(M(t)=\mathbb E\exp(tL)\), using \(\sum w_e^2|y_e|^2\le L\)
gives \((c\beta-2t)M'(t)\le C_J M(t)\).
The extended potential is at least a positive quadratic plus
a linear term at each finite region and wall strength, so the
integration is justified for \(t\) a small enough fraction of
\(\beta\). Integrate to \(t=c'\beta\) and take the wall limit.
This bounds every fixed moment of \(\sqrt\beta y_J\) uniformly.
At zero boundary center the weights on any coordinate of
\(Q\) at each interpolation parameter.

## 2. Comparison on the bounded chart

On \(Q\) with zero boundary let \(D_Q\) be the principal
compression of the full stationary Hessian. Compare
\(\tfrac12 y^T D_Qy\) with the exact energy and Haar term
by linear interpolation on the common product balls.
The energy minus the quadratic is the sum of the local
plaquette Taylor remainders after second order, up to
irrelevant constants. The linear terms sum to zero by
stationarity. For each remainder \(R_p\), the gradient is
supported on the plaquette, and its \(L^2\) norm under any
interpolated density is \(O(1/\beta)\) by the fourth moments
in §1. Each single-link negative log Haar gradient has
\(L^2\) norm \(O(1/\sqrt\beta)\). For a fixed-degree
polynomial \(f(\sqrt\beta y_J)\), its gradient has \(L^2\)
norm \(O_f(\sqrt\beta)\).

Differentiate the interpolated expectation. A plaquette
term is \(-\beta\operatorname{Cov}(f,R_p)\). A Haar term
is a covariance without \(\beta\). Use the \(L^2\)-gradient
version of the weighted bound in R501, retaining gradient
norms in its semigroup proof. Each plaquette term is
\(O_f(\beta^{-1/2}e^{-c\,d(J,p)})\), and the Haar terms
are \(O_f(\beta^{-1})\) after summing. The distance weights
are summable uniformly because \(J\) is fixed. This gives
the asserted difference from the restricted quadratic
expectation. The interpolation is differentiated only with
the walls removed, on the compact product balls where the
weighted covariance bound persists.

## 3. Replacement of the local boundary and of the Gaussian

In the exact full conditional law use the radius-\(R\)
neighborhood of the mark \(J\) and condition on the local
good event in \(Q\cup\partial Q\). Its complement has
probability at most \(C(1+R)^d e^{-b\beta}\) by R518.
Hölder and the unrestricted moments of R518 bound the
effect on the expectation of \(f\) by a constant times
the square root of that probability. Conditional on
the good exterior, the exact conditional mean on the
\(Q\)-balls has the selected boundary inputs. Interpolate
those boundary logarithms to zero. Along this path the
local test has gradient \(L^2\) norm at most \(C_f\sqrt\beta\)
by §1 at the logarithmic radius. The boundary scores are
uniformly Lipschitz on their fixed-range supports.
The formula of R501, with the factor \(\beta\) from
differentiating and \(1/\beta\) from covariance, gives
a total boundary error of order
\[
                         C_f\sqrt{\beta}(1+R)^d e^{-cR}.
\]
Increase the logarithmic radius coefficient to make this
\(O_f(\beta^{-1/2})\). These constructions also cover a
patch that includes the entire torus, with no boundary
error in that case.

The normalized quadratic in the balls differs from the
entire zero-boundary Gaussian by an exponentially small
error for the mark, using its uniform one-link tails,
a union bound over \(Q\), and Gaussian polynomial moments.
For the zero-boundary covariance \(D_Q^{-1}\) and full
covariance \(D^{-1}\), use the finite-range Neumann expansion
of R483b. Their coefficients between links in \(J\) agree
through a number of terms proportional to \(R\), since the
paths through the eliminated region are absent before
that length. The remaining operator-norm series tails are
\(O(e^{-cR})\). Gaussian moments on \(J\) compare by Wick's
formula with that error. This proves the announced
uniform local approximation.

Every law above fixes the same coarse observations. The
result also applies with time-inhomogeneous coarse data
in the small-curvature regime. No conditional transfer is
inferred for such an inhomogeneous cube. This proves a
local Gaussian comparison for a single constrained
step, with no iteration, large-field background partition
bound or infrared statement.
