# YM-R487a. Volume-uniform error for a local Wilson fiber Hessian

Assume the flat-fiber moments of R487 and Gaussian coupling
of R484b. Let \(W(s)\) be a smooth coarse source that is
one at \(s=0\) and varies on a fixed finite set \(S\) of
coarse edges. Assume the first two source speeds at zero
are bounded by one. Constants below depend on \(|S|\),
the prescribed speed bounds and the dimension. They are
independent of the fine torus size and of beta. Then the
second derivative of the centered pressure error of R484
satisfies
\[
 \left|\left.\partial_s^2\left[
 F_\beta(W(s))-\beta H_*(s)-\tfrac12\log\det D_s
                         \right]\right|_{s=0}\right|
                  \le C_{S,d}\beta^{-1/[8(d+2)]}.       \tag{19}
\]
The pure beta and volume normalization in R484 is
constant along this curve.

## 1. Locality of the differentiated action

At zero, differentiate the stationary equations once.
The source derivative enters through a fixed-radius
neighborhood of \(S\), and the free-field stationary
derivative is obtained by the inverse in R483b (4).
Thus the derivative is exponentially localized around
\(S\). The differentiated equation of order two has
sources from the bounded speed and acceleration and
from local products involving the localized first
derivative. Its solution is localized by the same
inverse. At the centered translated configuration each
of \(H_s'\) and \(H_s''\) has zero constant and linear
terms. Write \(Q_s=\tfrac12 y^T D_s y\). Taylor expansion
on each plaquette, with the linear terms summed before
estimating, gives
\[
 |H_s^{(j)}(y)-Q_s^{(j)}(y)|
       \le C\sum_e \omega_e |y_e|^3 \qquad (j=1,2),
\]
for a nonnegative summable envelope
\(\omega_e\le C e^{-c\operatorname{dist}(e,S)}\).
The quadratic derivatives have uniformly bounded row
degree and the same type of envelope. All derivatives
here are taken at zero, and the logarithm chart can
be the full product of radius-\(\pi\) balls as in R484b.

## 2. Local covariance in the coupled laws

Write \(X=\sqrt\beta\,Y\) and \(Z=\sqrt\beta\,G\) in
the symmetrized coupling of R484b, evaluated at flat
data. Its per-link \(L^2\) discrepancy is
\(C\beta^{-\delta/2}\), \(\delta=1/(d+2)\).
R487 (18) and the Gaussian covariance bound give
uniform sixth moments for all scaled links. Interpolating
\(L^2,L^6\) to \(L^4\) gives
\(\|X_e-Z_e\|_4\le C\beta^{-\delta/8}\).
For each matrix term of a localized quadratic
difference, apply Hölder to
\((X_e-Z_e)X_f+Z_e(X_f-Z_f)\).
Summing against the coefficient envelope gives
\[
 \|\beta Q_s^{(j)}(Y)-\beta Q_s^{(j)}(G)\|_2
                          \le C\beta^{-\delta/8}.
\]
The cubic Taylor error after multiplication by beta
has \(L^2\) norm \(O(\beta^{-1/2})\), by the same sixth
moments and Minkowski. In particular
\(\beta H_s'(Y)\) and \(\beta Q_s'(G)\) are bounded
in \(L^2\) and differ in \(L^2\) by at most
\(C\beta^{-\delta/8}\). Their variances differ by that
order as well. The expectation of the second
derivatives has the same bound, using \(j=2\).
The exact energy-minus-variance identities obtained
by differentiating the actual and Gaussian partitions
now give (19).

In particular each fixed ordered pair of coarse edges
has a uniform mixed-entry error by polarization. The
constant can be uniform over their positions, using the
sum of two exponential envelopes. This yields no summable
bound over a growing collection of sources, since the
error here has no distance decay between the two source
centers. It also concerns the local constrained fiber
Hessian. A statement about the unconditioned transfer
gap requires another argument.
