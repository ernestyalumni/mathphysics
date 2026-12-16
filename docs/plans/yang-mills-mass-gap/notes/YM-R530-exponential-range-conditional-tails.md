# YM-R530. A local reset with exponentially decaying interactions

Let \(X\) be the free links of a rectangular periodic lattice, with
a distance whose balls have volume \(O((1+s)^d)\), uniformly in the
periods. Let \(y_e\) be principal logarithms at a given center on
a product of SU(2) link spaces. Suppose the conditional density
is proportional to \(e^{-\beta H(y)}\prod_e j(y_e)\), where \(j\)
is the SU(2) Haar factor. Allow \(H\) and its center to depend on
external coarse data and on \(\beta\). Assume uniform constants
\(m,M,C,\alpha>0\) such that on the entire product of principal balls
\[
 m\|y\|_2^2\le H(y)-H(0)\le M\|y\|_2^2,\qquad
       \|\partial_e\partial_b H(y)\|\le C e^{-\alpha d(e,b)}.     \tag{1}
\]
Then every nonempty set \(S\) satisfies
\[
 \mathbb E\exp\!\left(c\beta\sum_{e\in S}|y_e|^2\right)
                                      \le e^{C_1|S|}.           \tag{2}
\]
In particular the all-marked displacement event at radius \(r\)
has probability at most \(\exp(C_1|S|-c\beta r^2|S|)\).
Constants depend on (1) and the volume bound only.
This is a paper derivation pending independent review.

R518 gives the finite-range version. The new point here is how
to pay for the entire exterior when every variable can interact
with every other variable.

## 1. The whole exterior enters through a weighted norm

Fix a region \(Q\) deterministically. Split the logs into inside
\(u\) and outside \(z\), and put
\[
 A=\sum_{e\in Q}|u_e|^2,\qquad
 B=\sum_{b\notin Q}e^{-\alpha d(b,Q)}|z_b|^2.
\]
In the integral of the mixed derivative of \(H(su,tz)\), divide
the \(b\)-th column by \(e^{-\alpha d(b,Q)/2}\).
Since \(d(e,b)\ge d(b,Q)\) for \(e\in Q\), the rescaled block
entries are bounded by \(Ce^{-\alpha d(e,b)/2}\).
The row sums and column sums are uniformly bounded by the ball
volume estimate. The Schur bound gives
\[
 |H(u,z)-H(u,0)-H(0,z)+H(0,0)|\le K\sqrt{AB}.
\]
Use the cost bounds in (1) at \(z=0\), and apply Young's
inequality to this mixed term, to get
\[
  3mA/4-\kappa B\le H(u,z)-H(0,z)
       \le (M+m/4)A+\kappa B,\qquad \kappa=K^2/m.              \tag{3}
\]
This is pointwise for all exterior coordinates, including large
ones.

At any fixed exterior integrate the upper cost bound in (3)
over inside log balls of radius \(\beta^{-1/2}\) for \(\beta\ge1\).
Their product Haar mass is bounded below by
\((c_0\beta^{-3/2})^{|Q|}\).
In the numerator for \(A\ge a,\ B\le\eta A\), choose
\(2\kappa\eta\le m/4\). The lower cost bound in (3) gives a
factor \(e^{-\beta ma/4}\) times the product Gaussian integral
with exponent \(-\beta m A/4\).
Both normalizations use \(H(0,z)\) and the same exterior.
Cancellation of \(\beta^{-3|Q|/2}\) gives
\[
 \mathbb P\{A\ge a,\ B\le\eta A\mid z\}
                \le \exp(C_2 |Q|-m\beta a/4).                 \tag{4}
\]
This also holds unconditionally. The condition \(B\le\eta A\)
is part of the estimated event.

## 2. A shell selected by maximum growth ratio

Set \(Q_j=\{e:d(e,S)\le jR\}\) for an integer \(R\ge1\) and
let \(A_j\) be the log energy in \(Q_j\).
Increase \(R\) if desired, but keep it independent of volume.
Take \(\delta>1\) so close to 1 that with \(r=e^{-\alpha R}\)
\[
                r\delta<1,\qquad
                  \frac{\delta-1}{1-r\delta}\le\eta.
\]
For each configuration let \(j\) be the least maximizer of
\(A_j/\delta^j\) over all \(j\ge0\). It exists since after
saturation \(A_j\) is constant. Even when \(A_0=0\) this
convention is harmless. This \(j\) satisfies
\(A_j\ge\delta^j A_0\) and
\(A_{j+k}\le\delta^k A_j\) for \(k\ge1\).

An exterior point of \(Q_{j+k}\setminus Q_{j+k-1}\)
has distance from \(Q_j\) at least \((k-1)R\).
Summation by parts bounds the exterior weight of \(Q_j\) by
\[
 \begin{aligned}
 B_j&\le\sum_{k\ge1}r^{k-1}(A_{j+k}-A_{j+k-1})\\
    &=(1-r)\sum_{k\ge1}r^{k-1}A_{j+k}-A_j\\
    &\le \frac{\delta-1}{1-r\delta}A_j\le\eta A_j .
 \end{aligned}                                                  \tag{5}
\]
Thus the selected \(j\) already has small *total* weighted
exterior, even if a farther shell has a large unweighted energy.
The random choice is used only for a union bound over the
deterministic sets \(Q_j\).

Write \(n=|S|\). Applying (4) at
\(a=\delta^j t n/\beta\), and using
\(|Q_j|\le C_3(1+j)^d n\), gives
\[
 \mathbb P\{\beta A_0\ge tn\}
  \le\sum_{j\ge0}\exp\{C_2 C_3(1+j)^d n-(m/4)\delta^j tn\}.
\]
For sufficiently large fixed \(t\) this is bounded by
\(C_4 e^{-(m/8)tn}\). Integrate this tail as in R518 to obtain
(2). When \(\beta<1\) and (1) is available, the deterministic
bound \(\beta |y_e|^2\le\pi^2\) suffices.

## 3. A small perturbation of the centered action

Here is a sufficient condition to preserve (1). Suppose \(H_0\)
has the bounds in (1), is stationary at the center, and has
uniformly continuous Hessian in the sup log norm near the center,
with a modulus in absolute block row sums uniform in the tori.
Suppose a perturbation \(G\) has sup gradient at the center
at most \(\zeta\) and absolute Hessian block row sums at most
\(\zeta\) on the full log chart, in coordinates centered at
all points within \(C\zeta\) of the center. Assume the same
exponential block bound for the perturbed action in those
charts and the full-ball translation bound specified below.
For sufficiently small \(\zeta\), the center of
\(H_0+G\) moves by \(O(\zeta)\) per link and (1) still holds.

For the Newton contraction the inverse of the reference Hessian
has summable rows. To see this for exponential range,
conjugate by a diagonal exponential distance weight of rate
\(a\) about a fixed link. By Schur summation the conjugation
changes the Hessian in operator norm by \(O(a)\) for \(a\)
small enough. Invert the conjugated matrix using the positive
spectral floor of the original Hessian and a Neumann series.
Taking the centered matrix columns gives exponentially bounded
inverse entries and hence a uniform absolute row sum. The
usual sup-norm fixed inverse Hessian map produces a stationary
point.

For global excess in the recentered chart, write \(u\) for the
sup-small center displacement, with left translated exponential
coordinates. Along the product principal paths from the new
center, compare \(H_0(e^y e^u)\) to \(H_0(e^y)\).
A sufficient additional uniform hypothesis is a full-ball
bound \(C\|u\|_\infty\) on absolute block row sums of the second
log derivative of this difference. Finite-range smooth group
potentials with uniform third derivatives, or a sum of smooth
potentials with a summable third-derivative row bound, have
this property. The difference plus \(G(e^y e^u)\), after
subtracting its value at zero, has zero derivative at zero by
stationarity in both charts. Its Taylor remainder is
\(O(\zeta)\|y\|_2^2\). Therefore the lower and upper centered
quadratic bounds persist. This verifies the global conclusion
under the stated full-ball translation bound; the near-center
Hessian modulus alone supplies only the stationary point.

## 4. Application and scope

For the R529 conditional averaged map, use the actual energy
including the Haar logarithmic determinant. Its interactions
have fixed range and its global excess is (5) of that note.
Equation (2) follows without treating the coarse action as
Wilson again. The same conclusion would hold on a subsequent
fiber if its actual induced energy satisfies (1), or obeys
the verified centered perturbation conditions in Section 3.
Small-curvature linearization alone, or an annealed estimate
on a Hessian in the ordinary ensemble, does not verify those
pointwise hypotheses. This leaves multiscale stability and the
physical infrared gap open.
