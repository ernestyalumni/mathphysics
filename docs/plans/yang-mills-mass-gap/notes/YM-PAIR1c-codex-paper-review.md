# YM-PAIR1c. Independent audit of the bounded finite suffix reduction

Reviewed c543431c6f47e407d604ea4b543641119daaa2f2,
YM-PAIR1c-chain-message-reduction.md, Sections 1–5.
Verdict **ACCEPT**. Independent same-family paper review.
The obstruction, projective message truncation, large-field
reset, binary boundary supremum reduction, finite parameter
cover and odds stability estimate are valid in their stated
scope. No completed finite-family certification or uniform
actual-chain odds bound below one follows. No numerical tests
or hardware use.

## 1. Actual incoming message and the tilt obstruction

For \(F(v)=\log Z(|v|)\), its Hessian at \(v=\beta y\)
has axial value \(A'(\beta)\) and transverse value
\(A(\beta)/\beta\). Taylor expansion in \(a n\) gives
exactly (1), with uniform remainder by compactness and
smoothness in an annulus at fixed positive \(\beta\).
The chosen receiving field cancels the linear term.
After removing the constant, the remaining exponent is
\(c a^2t^2+O(|a|^3)\), with
\(c=(A'-A/\beta)/2<0\) by strict decrease of \(A(r)/r\).
The normalized y law has transverse symmetry and hence
zero mean of \(s=e\cdot y\) for \(e\perp n\).

The Haar moments on \(S^3\) are \(E(t^2)=E(s^2)=1/4\)
and \(E(t^2s^2)=1/24\). Thus the first change in \(E(s^2)\)
under the normalized density is
\[
    c a^2 (1/24-1/16)=-c a^2/48
      =\frac{A(\beta)/\beta-A'(\beta)}{96}a^2 .
\]
This is positive at small nonzero \(a\), and the
remainder is \(O(|a|^3)\). The spherical coordinate
energy is \(1-E(s^2)\), giving Rayleigh quotient below
three. In a longer path a fixed other neighbor changes
only the onsite linear field and can be canceled,
so the example also occurs in this conditional model.
This actual message need not preserve the isolated
spherical tilt covariance or Poincare bounds. The
stronger isolated pair correlation bound of R133/R136
and Leake--Li Lemma 23 does not establish either property
for such a nonlinear field.

For any additional affine subtraction, compare the
average of the log residual at \(n,-n\) to its average
at \(e,-e\). The affine terms cancel, whereas their
quadratic terms differ by \(c a^2\). The oscillation
is at least the absolute value of this difference up
to the uniform \(O(|a|^3)\). The expansion itself gives
the matching upper bound after the original affine
subtraction. This checks the second-order obstruction.

## 2. Projective contraction, including the actual normalization

An incoming transfer can be scaled to integrate a
probability \(\lambda\) against \(\exp(\beta x\cdot y)\);
its values before any further scaling lie in
\([e^{-\beta},e^\beta]\). Hence its log oscillation is
at most \(2\beta\), also for a constant or point-pinned
start.

For a positive kernel \(K\) with log cross-ratio diameter
\(\Delta\), the normalized rows tilted by \(w_s\) have a
likelihood ratio between \(a,b\) with \(b/a\le e^\Delta\),
regardless of the normalization constants and common
tilt. The chord majorant of the positive part as a function
of that ratio yields TV at most
\((1-a)(b-1)/(b-a)\). For \(r=b/a\), this bound equals
\((1+r-ra-1/a)/(r-1)\), at most
\((\sqrt r-1)/(\sqrt r+1)\) by the arithmetic-geometric
mean inequality; identical rows give zero. The derivative
of each \(\log(Kw_s)(x)\) along the multiplicative
interpolation is the normalized row mean of \(\log(w/v)\).
Thus the difference of two derivatives is at most
\(\tanh(\Delta/4)\operatorname{osc}\log(w/v)\).
Integrating from \(s=0\) to one proves (3). Positivity
also gives nonexpansion since the outgoing pointwise ratio
is a weighted average of the incoming ratio.

The two-transfer product has kernel
\(Z(|b+\beta x+\beta z|)e^{c\cdot z}\); its separate onsite
factor cancels in the diameter. The linear tilt Hessian
is bounded by \(I/4\), so the mixed derivative across two
unit-sphere chords costs at most
\(\beta^2 |x-x'||z-z'|/4\le\beta^2\). The sharper bound
agrees with PAIR1b Section 4 and its independent review.
In particular the lower symmetric log sum is at least
\(2F(m)\) by convexity, and its upper counterpart is
at most \(2\log Z(\sqrt{|m|^2+|a+c|^2})\) by the
concavity in the squared radius. With \(F(0)=0\),
the increment is at most \(2F(a+c)\), by the decreasing
nonnegative derivative in squared radius. Since
\(|a+c|\le2\beta\), either crossed sign is bounded by
\(2\log Z(2\beta)\). Both real arguments in the chords
are evaluated in the actual normalized Haar integral.

At \(\beta\le12/5\), dominate \(\beta^2\) by \(29/5\)
in the positive series. The successive ratios are
\((29/5)/((j+1)(j+2))\); multiplying gives the stated
first-five-term upper bounds. Beyond the fifth term the
ratio is strictly less than \(1/5\), so the remainder is
less than \(0.40/4=0.10\). The total is less than nine,
giving \(\tanh(\Delta/4)<4/5\). This contraction is
uniform over the onsite fields. Replacing the incoming
message to the last \(2m\) transfers by a constant costs
at most \(2\beta\) initially and at most
\(2\beta(4/5)^m\) at the end. Shorter chains use their
actual free or pinned start. No unbounded normalization
factor is charged along this truncation.

## 3. Large-field concentration and endpoint odds

Under \(\nu(dy)\propto e^{M n\cdot y}w(y)d\sigma(y)\),
the chord distance and dot product obey
\(|y-n|^2=2(1-n\cdot y)\). On the outside of the radius
\(\delta\) cap, the exponential is bounded above by
\(e^{M(1-\delta^2/2)}\). On the \(\delta/2\) cap the
denominator integral is at least
\(C(\delta/2)e^{M(1-\delta^2/8)}\inf w\).
Using \(\sup w/\inf w\le e^{2\beta}\) proves (6).
After dividing the outgoing message by the point pin
message, its value is \(E_\nu e^{\beta x\cdot(y-n)}\)
up to a constant independent of \(x\).
The inner cap contributes between
\((1-p)e^{-\beta\delta}\) and \(e^{\beta\delta}\);
the remaining contribution is between zero and
\(p e^{2\beta}\). Taking the log range and factoring
\(e^{\beta\delta}\) from the upper bound gives (7).
First choosing \(\delta\) small and then \(M\) large
makes it arbitrarily small. The last field exceeding
the selected bound can reset its outgoing message
to the pin, discarding its preceding history, because
later transfers are nonexpansive and have bounded
fields by the choice of this last field.

For the integrated pair, the conditional row on the
large-field endpoint relative to \(\nu\) is
\(e^{\beta x\cdot(y-n)}/E_\nu e^{\beta x\cdot(y-n)}\).
Its common cap-restricted part has mass at least the
\(\alpha\) of (8), uniformly in \(x\). Fix exactly this
minorization mass, and subtract its common probability
measure from each row to form the normalized residual
rows. Under any opposite-endpoint prior, one may use
an independent Bernoulli selector of probability
\(\alpha\). On the common part \(Y\) is independent of
\(X\), so the prediction of a centered \(f(X)\) is zero.
On the other part its squared norm is bounded by
\(E f^2\), since the selector preserves the prior.
The predicted variance given \(Y\) and the selector
is at most \((1-\alpha)E f^2\). Forgetting the selector
can only decrease it. This proves the desired uniform
squared maximal correlation bound and odds upper bound.
No assumption on the other endpoint field or other
incoming message is needed.

## 4. Exact binary boundary reduction

For fixed suffix kernels and left input probability
\(\sigma\), varying the right probability \(\tau\)
in (9) changes only the \(Y\) factor. Under normalization
the resulting distributions are exactly mixtures of the
point-right-boundary components with mixture density
proportional to the corresponding partition constants
times the original boundary law. Conversely for
any desired mixing law, dividing its weights by the
partition constants and normalizing realizes it
by a choice of \(\tau\). These constants are strictly
positive and continuous on the compact boundary sphere.

The conditional \(X\mid Y\) is common to the components.
For any \(f(X)\), its predictor into \(Y\) is the same
function in all components, so under a mixture \(\alpha\)
its explained variance is
\(E_\alpha a_v+\operatorname{Var}_\alpha(m_v)\),
and its residual variance is \(E_\alpha r_v\).
Suppose all binary-component mixtures have odds at most
\(t\). This includes the point mixtures and hence
\(J_v=t r_v-a_v\ge0\) for each component.
For two components with weights \(u,1-u\),
\[
   u(1-u)(m_v-m_{v'})^2\le uJ_v+(1-u)J_{v'} .
\]
Divide by \(u(1-u)\) and minimize in \(u\in(0,1)\);
the infimum of \(J_v/(1-u)+J_{v'}/u\) is
\((\sqrt{J_v}+\sqrt{J_{v'}})^2\), including zero
values by limits. Thus the intervals centered at
\(m_v\) with radius \(\sqrt{J_v}\) intersect pairwise.
Closed intervals on the line with this property
have a common point (each is bounded and one fixes
a compact interval for the intersection). Using that
point as a trial center gives
\(\operatorname{Var}_\alpha(m_v)\le E_\alpha J_v\)
for any mixture, proving the same odds bound.
Taking the supremum over \(f\) and using both inequalities
proves equality of the two suprema in the right boundary.

The left and right suprema can be interchanged. For
each fixed binary right boundary, reverse the roles of
the two variables to use the common \(Y\mid X\) and
reduce the left boundary to a binary mixture.
The partition reweighting preserves support size.
For fixed finite fields and continuous positive kernels,
joint densities over all binary parameters have a
common positive lower bound and finite upper bound
relative to product probability Haar. For a centered
Haar unit test the prediction residual is at least
this lower bound, using the infimum over functions
of the opposite variable in the product reference
law. This bounds all odds uniformly. The compact
binary parameter dependence is continuous in the
joint density uniformly on the two spheres. Equation
(10), checked below, then gives continuity of the
odds, so the finite-dimensional supremum is attained.
For zero suffix length one can retain the positive
boundary-bond kernel directly. Free constant starts
are treated separately. Arbitrary input boundary laws
can enlarge the actual suffix class, as the source
states.

## 5. Cover and error transfer to the actual pair

The suffix error \(2\beta(4/5)^m\) is at most \(\eta/8\)
for the stated integer choice. A last large-field reset
can be used instead with the same error allowance.
The high-field endpoint minorization can discard
such endpoint parameters once the desired odds cutoff
is fixed. Thus each retained list has length at most
\(2m\), with bounded fields. In the fixed exterior
linear-column setting at most six unit staples
contribute at a site, establishing the \(6\beta\) bound.

Changing a field by a vector of Euclidean norm at
most \(\zeta\) changes its log factor by oscillation
at most \(2\zeta\). Later pairs of transfers contract
by \(4/5\); one remaining transfer is nonexpansive.
The total error in one suffix is bounded by
\[
 2\zeta\sum_{j\ge0}(4/5)^{\lfloor j/2\rfloor}=20\zeta .
\]
The two endpoint field factors add at most \(4\zeta\).
With \(\zeta=\eta/176\) the total is \(\eta/4\).
A rectangular grid of spacing at most \(\zeta\)
in dimension four has Euclidean nearest-grid error
at most \(\sqrt4\,\zeta/2=\zeta\). Its enclosing
cube may include points outside the field ball,
which is conservative for an upper certificate.
There are at most \((\lceil 2B/\zeta\rceil+1)^4=N_B\)
points; counting the two suffix lengths and at
most \(4m+2\) fields gives the displayed cover count.

Moving boundary atoms by chord at most \(\xi\)
changes the one-bond log oscillation by at most
\(2\beta\xi\), including a positive binary combination
because the same pointwise exponential bounds hold
termwise. Perturbing its mixture weight by \(h\)
changes the unnormalized message by absolute value
at most \(2e^\beta h\), and the original message
is at least \(e^{-\beta}\). Therefore its pointwise
relative error is at most \(2e^{2\beta}h\), giving
the stated log range for a positive denominator.
A maximal \(\xi\)-separated sphere set covers the
sphere and its ambient disjoint radius-\(\xi/2\)
balls lie inside radius \(1+\xi/2\), giving the
stated four-dimensional packing count. The constant
start is separate. The first boundary bond may be
included in the positive incoming kernel before the
remaining suffix transfers, so the one-bond bound
propagates by nonexpansion.

Both truncation or reset errors total at most
\(\eta/4\), the field net costs at most \(\eta/4\),
and the two boundary errors at most \(\eta/4\).
Their log oscillations add for the unnormalized
edge density, leaving room within the asserted
\(\eta\) budget. If one unnormalized joint density
is a rescaled factor between one and \(e^\eta\)
times the other, the single normalization factor
appears in both the upper variance bound and
lower prediction residual bound. The infimum over
constant centers bounds the former; the infimum
over all measurable predictors of the opposite
variable bounds the latter. Taking the supremum
of the resulting ratios over nonconstant tests
gives \(1+q_\mu\le e^\eta(1+q_{\mu_0})\) by total
variance and the definition of maximal correlation.
Reversing the roles gives (10). The laws have bounded
density ratios and the same square-integrable test
spaces, so no measure-dependent optimization has
been lost. This is the correct stability for actual
joint odds despite changing both marginals.

For \(\eta=0.01\), \(\beta\le2.4\), \(m=40\), the
suffix error is bounded by \(4.8(0.11)^4<0.00125\),
as stated. The explicit cover size can be extremely
large. The paper result only supplies a finite
domain and conservative error budget; the maximum
odds on the covering family has not been certified.
The physical exposure gate and mass gap remain open.
