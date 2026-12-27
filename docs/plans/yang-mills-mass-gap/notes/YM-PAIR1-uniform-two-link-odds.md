# YM-PAIR1. Uniform prediction odds for an actual SU(2) Wilson link pair

## Result

For normalized Haar measure on the unit sphere S³ and real four-vectors b,d, consider the probability law
\[
 d\mu(X,Y)\propto
       \exp(b\cdot X+d\cdot Y+\beta X\cdot Y)\,dX\,dY .              \tag{1}
\]
For \(119/50\le\beta\le12/5\), including the target \(11949/5000\), the maximal correlation \(\rho(\mu)\) obeys the uniform estimate
\[
 q_{\rm pair}:=\frac{\rho(\mu)^2}{1-\rho(\mu)^2}
       \le \frac{41\beta^2}{240}\le \frac{123}{125}<1.             \tag{2}
\]
All fields b,d are allowed. In particular a genuine Wilson pair with just one shared plaquette, under fixed values of all remaining links, has (2): the interaction in that plaquette is \(\beta X\cdot OY\) for an orthogonal map O furnished by its fixed links and the orientation, and the remaining terms involving either individual link furnish the two fields. Rotate Y by O. The native quaternion convention does not affect this statement.

The odds here are for the normalized **actual two-link joint law**. The result requires neither a supremum over arbitrary priors on Y nor a restriction of the two fields to strong-staple events. It is an input for pair prediction, with no claim of a bound on a large-block shell channel or a volume-uniform gap.

**Status:** analytic result, independent paper review pending. No measurement, CPU numerical certificate or GPU run. Compare the looser pair estimate in R552cn at `66889ec30`.

## 1. Tilt functions and conditional covariance

For axial tilt field r define
\[
 Z(r)=\int_{S^3}e^{r x_1}d\sigma(x),\qquad A(r)=(\log Z)'(r).
\]
The axial coordinate t has untilted density \((2/\pi)\sqrt{1-t^2}\) on [-1,1]. Its even moments are \((2j)!/[4^j j!(j+1)!]\) by the beta integral. Integrating by parts using \((1-t^2)^{3/2}e^{rt}\) gives
\[
 E_r t^2=1-3A(r)/r,\qquad A'=1-A^2-3A/r .
\]
At r=0, A(0)=0 and A'(0)=1/4. The moment series and its derivative give
\[
 Z(r)=\sum_{j\ge0}\frac{(r^2/4)^j}{j!(j+1)!},\quad
 \frac{A(r)}r=E_r^{\rm series}\frac1{4+2j},                         \tag{3}
\]
where the series expectation uses its displayed positive normalized summands. The latter expectation decreases in r: its derivative with respect to log(r²/4) is the covariance of a decreasing function of j with j. The quotient extends smoothly to r=0 at 1/4. Hence \(0<A'\le A/r\le1/4\) for r>0, the positivity being the axial variance. The axis-transverse covariance eigenvalues of the spherical tilt are A' and A/r, the latter from rotational symmetry and the second moment above. In particular its full four-dimensional covariance is at most I/4.

We will also need the following elementary bounds:
\[
 \frac1{3/2+\sqrt{r^2+25/4}}
 \le \frac{A(r)}r
 \le \frac1{1+\sqrt{r^2+9}}.                                      \tag{4}
\]
For c=1 or 3/2 put B(r)=r/(c+s) with s=\(\sqrt{r^2+(4-c)^2}\). The numerator of \(B'-(1-B^2-3B/r)\) over \((c+s)^2\) is \((s-3)^2/s\) when c=1 and \(-5/2+(25/4)/s\) when c=3/2. These are respectively nonnegative and nonpositive. If e=B-A, then
\(e'+(A+B+3/r)e=B'-(1-B^2-3B/r)\).
The factor \(r^3\exp(\int_0^r(A+B))\) is positive for r>0, with the product of the factor and e tending to zero as r decreases to zero. Integration proves (4), including its extension at zero. No comparison at the singular endpoint was assumed.

## 2. A Poincare inequality for an arbitrary linear tilt on S³

For any real a, the measure \(d\pi_a\propto e^{at}d\sigma\) satisfies
\[
            \operatorname{Var}_{\pi_a}(F)
               \le \frac13 E_{\pi_a}|\nabla_{S^3} F|^2 .          \tag{5}
\]
Here and below the sphere is the unit sphere with its ordinary round metric. To prove (5), parameterize \(X=(t,\sqrt{w}\,\omega)\), with \(w=1-t^2\) and \(\omega\in S^2\). Under the axial tilt the conditional angular law is uniform, and the axial measure \(dm_a\propto\sqrt w e^{at}dt\). The energy equals the integral of \(w|\partial_t F|^2+w^{-1}|\nabla_{S^2}F|^2\). Write the radial generator
\[
 L_a=w\partial_t^2+(-3t+aw)\partial_t .
\]
The axial mean of F and its positive-degree S² harmonics are orthogonal for both the variance and this energy.

For the radial mean, take any nonconstant radial eigenfunction \(-L_a f=\lambda f\). Such modes follow from the self-adjoint elliptic generator on the compact sphere by restricting to the closed rotationally invariant subspace. Eigenfunctions are smooth on S³, and axial invariance gives a smooth function of t at both poles. Differentiating the equation for g=f' gives
\[
 (-L_{1,a}+3+2at)g=\lambda g,\qquad
 L_{1,a}=w\partial_t^2+(-5t+aw)\partial_t .
\]
The latter diffusion is symmetric for the measure proportional to \(w^{3/2}e^{at}dt\). For \(u=e^{-2at/5}>0\),
\[
 \frac{(-L_{1,a}+3+2at)u}{u}
     =3+\frac6{25}a^2w\ge3 .
\]
The positive-test identity for scalar symmetric diffusion L with variance measure m is
\[
 \int [w|g'|^2+Vg^2]dm
   =\int w u^2|(g/u)'|^2dm
      +\int [( -L+V)u/u]g^2dm .
\]
It follows by expanding the square and integration by parts. In this radial application the boundary term vanishes since \(wm\) has density proportional to \(w^{5/2}e^{at}\), u is smooth positive and g is smooth to the endpoints. The eigenvalue is thus at least 3, proving the radial variance bound by spectral decomposition.

For each angular harmonic of degree \(\ell\ge1\), coefficient f(t) has quadratic form for \(-L_a+\ell(\ell+1)/w\) in m_a. Take \(u=\sqrt w\, e^{-at/5}\). Direct differentiation gives
\[
 \frac{(-L_a+2/w)u}{u}=3+\frac4{25}a^2w\ge3.
\]
The positive-test identity again applies. For smooth ambient F the positive angular degree coefficient satisfies f=O(\(\sqrt w\)) at both ends, because its angular mean-zero part vanishes at the pole. The boundary term has magnitude bounded by a constant times \(w^{3/2}|u'/u| f^2=O(w^{3/2})\). Thus there is no imposed boundary condition beyond smoothness on the sphere. The larger angular eigenvalues only increase the potential. Parseval, the axial mean estimate and density of smooth functions in the energy space give (5). The direction of a general real four-vector linear field is immaterial by rotation, including a zero field.

## 3. Marginal comparison for the interacting pair

The X-marginal of (1) is proportional to \(e^{b\cdot X}Z(|d+\beta X|)\). For \(D=|d|>0\) write t=\(d\cdot X/D\), and let
\[
 h(t)=\log Z(\sqrt{D^2+\beta^2+2D\beta t}).
\]
When D=0 the extra factor is constant. By (3),
\(h'(t)=D\beta A(r)/r\) at the displayed r, with its continuous value at zero, and h is concave on [-1,1]. Define
\[
 L=1+\sqrt{(D-\beta)^2+9},\quad
 U=3/2+\sqrt{(D+\beta)^2+25/4}.
\]
The upper and lower bounds in (4) are decreasing in r, so all derivatives of h lie between Dβ/U and Dβ/L. The triangle inequality on the two-dimensional Euclidean norm gives \(U-L\le1/2+2\beta\) (increase 5/2 to 3 in the upper square root before subtracting).

Here is a rational uniform estimate on their product. Dot the two vectors in those norms with the unit vectors (8/17,15/17) and (12/13,5/13), respectively. This gives
\[
 L\ge l+(8/17)D,\quad l=(62-8\beta)/17\ge214/85,
 \qquad
 U\ge u+(12/13)D,\quad u=(32+12\beta)/13\ge1514/325 .
\]
These dot estimates hold even when D-β is negative. Expanding the product divided by D and applying the arithmetic-geometric mean inequality,
\[
 \frac{LU}{D}\ge
   \left(\sqrt{(12/13)l}+\sqrt{(8/17)u}\right)^2 > 9.
\]
Indeed the two terms inside the sum of squares are respectively greater in square than 232/100 and 219/100; the product of those rational squares exceeds \((9/4)^2\), making the lower estimate 2.32+2.19+4.5=9.01. The derivative spread therefore is at most
\[
 \Delta\le D\beta(1/L-1/U)
    < \frac{\beta(1/2+2\beta)}9 \le \frac{106}{75}.
\]
The oscillation of h minus its affine chord is at most Δ/2. In detail, if the minimum and maximum derivative bounds are m,M and the chord slope is p, concavity makes the residual nonnegative. Its value is bounded by the smaller of \((M-p)(t+1)\) and \((p-m)(1-t)\). Maximizing this minimum gives \(2(M-p)(p-m)/(M-m)\le(M-m)/2\), with a zero residual in the degenerate case. Applied with the above derivative interval, the marginal is a linear tilt as in (5) multiplied by a factor between 1 and \(e^{53/75}\), apart from normalization. Comparing variance by its infimum over constant centers and then comparing the derivative energy to that of the true marginal yields
\[
 \operatorname{Var}_{\mu_X}(F)\le
        \frac{e^{53/75}}3 E_{\mu_X}|\nabla_{S^3}F|^2
        < \frac{41}{60}E_{\mu_X}|\nabla_{S^3}F|^2 .               \tag{6}
\]
For the last strict comparison, \(\log(41/20)>2(21/61)+2(21/61)^3/3>53/75\) by the positive odd-power series of the log ratio and rational multiplication. All bounds above are exact uniform inequalities; no discretization or quadrature is used.

## 4. Uniform prediction bound

Conditional on X, Y is the linear tilt with field d+βX. For f(Y) square-integrable in the actual joint law (1), let F(X)=E[f(Y)|X]. Differentiating the normalized conditional law along unit tangents to S³ gives
\[
 \nabla_{S^3}F(X)=\beta P_X \operatorname{Cov}(Y,f(Y)\mid X),
\]
where P_X projects orthogonally onto the tangent plane, and the covariance is a four-vector. The differentiation holds for square-integrable tests since at fixed fields all smooth conditional densities and their derivatives are bounded and uniformly comparable to Haar on the compact sphere. The covariance eigenvalue bound from (3) and scalar Cauchy-Schwarz, tested against every unit vector, yield
\[
        |\nabla_{S^3}F(X)|^2
                 \le (\beta^2/4)\operatorname{Var}(f(Y)\mid X).
\]
Combining with (6) proves
\[
 \operatorname{Var}(E[f(Y)\mid X])
       \le \frac{41\beta^2}{240}E[\operatorname{Var}(f(Y)\mid X)] .
\]
By total variance the squared norm of the conditional prediction on centered L² is at most \(q_*/(1+q_*)\), with \(q_*=41\beta^2/240\le123/125\). This norm is squared maximal correlation (the centered conditional expectation operators are adjoints). It proves (2) and in particular \(1-\rho^2\ge125/248>1/2\).

## Scope and next open input

Equation (2) strengthens a pair loss for all fixed external fields at the target: at least 125/248 of the conditional variance remains unexplained by its partner. It may be used in a Hilbert-space conditional variance comparison that calls for this genuine pair prediction norm; an arbitrary separator law, a larger joint hidden/source block, or a simultaneous collection of overlapping pairs requires its own argument. Neither the Wilson martingale shell q budget of GLUE6j nor a running-coupling transport or mass gap follows here. It is unknown whether the constant in (2) can be significantly reduced, including whether the optimal uniform bound is attained by zero fields.

## Literature provenance and relation to an established stronger bound

After the proof froze at a7a30b89f, the PI identified earlier sources for both the ingredients and the pair conclusion. The unit-S³ tilt gap (5), including the two displayed ground tests, appears in D. Bhattacharjee, U. Bhattacharya, and J. M. Lockwood, *Mass Gap of Four-Dimensional Lattice Yang–Mills Theory for Every Compact Simple Group*, Hexagon preprint 2610.00341v4, dated October 30, 2026, Appendix I Lemmas 122–123 and Appendix J (https://hexagonmath.org/pdf/2610.00341v4). Lemma 123 also contains the two ratio bounds and the linear-tilt covariance estimate. These were independently rederived in §§1–2 above before the prior source was identified. Related earlier spectral-gap work is Li, Ma, and Zhang (2021), DOI [10.1016/j.spl.2020.108963](https://doi.org/10.1016/j.spl.2020.108963). The PI checked the radial dimension-minus-one and full dimension-minus-two bounds there.

A stronger uniform two-spin estimate already appears in YM-R133, section “A two-spin consequence” (commit d7ffb3e7), using the chordal transport estimate of YM-R136 (2). For (1) it gives \(\rho\le\beta/4\) by composing the Lipschitz contractions of both conditional prediction operators and testing a Lipschitz representative of the nonconstant top singular mode. At \(\beta\le12/5\), this implies \(q_{\rm pair}\le9/16\), sharper than (2). The PI also identified Leake and Li, arXiv:2611.05228, November 3, 2026, Lemmas 23 and 25, as independent related prior results. The present note provides a weaker alternative proof of the below-one pair odds bound. No novelty or priority is claimed for the ingredients or the pair result. The literature identification is attributed to the PI; my direct repository inspection confirmed the stated R133 argument.
