# YM-PAIR1b. Independent audit of the sharper tilt and Wilson time-column loss

Reviewed pin db04b78785e2ac7efa62bdf20165be26369abd46,
YM-PAIR1b-time-columns.md, Sections 1–6. Verdict **ACCEPT**.
Independent same-family paper review, December 23, 2026.
The alternate pair estimate and the triple bound apply to the actual normalized
laws with arbitrary linear fields in the stated coupling interval.
The uniform two-step diameter, conditional open-column composition,
and stride-loss implication are valid for arbitrary finite coupling
in their stated scope. The physical exposure hypothesis (10)
remains open. No numerical test, computation run or device use.

## 1. Convex derivative and the chord defect

Use the accepted PAIR1 proof at a7a30b89f with review 8b7c150ac.
Write \(A(r)=Z'(r)/Z(r)\), \(s=r^2\), and \(A(r)=rg(s)\).
The positive series for \(Z\) extends \(g(s)\) smoothly through
zero and its series covariance gives \(g'(s)<0\) for \(s>0\).
In the Riccati identity,
\(A'=g+2s g'\) and \(A^2=s g^2\). Thus differentiation gives
\[
 2s g'=1-4g-sg^2,\qquad
 2s g''=-(6+2sg)g'-g^2,\qquad
 2s g'''=-(8+2sg)g''-2g'(2g+sg').
\]
The first identity implies \(2g+sg'=(1-sg^2)/2\), strictly
positive since \(|A(r)|<1\) under finite tilt. With
\(I(s)=s^4\exp(\int_0^s g)\), the last identity yields
\[
 (I g'')'=-I g'(2g+sg')/s\ge0,\qquad s>0.
\]
The product tends to zero at \(s=0\) by the smooth series.
Hence \(g''\ge0\) on the closed nonnegative axis. This is
the needed convexity of \(h'(t)=D\beta g(D^2+\beta^2+2D\beta t)\).
It includes \(D=0\), for which \(h\) is constant, and a zero
radial argument at the endpoint when \(D=\beta\).

For \(h'\) in the stated interval of couplings, the PAIR1
derivative bounds give spread \(\Delta\le106/75\), uniformly
in \(D\). The exact expression for \(k(u)=h'(2u-1)\) is
\[
 k(u)-k(1)=-k'(1)(1-u)+
       \int_0^1 a k''(a)(1-u/a)_+\,da,\quad 0\le u\le1 .
\]
The formula follows by integrating \(k''\) twice. Both the
atom and the integral have nonnegative weights, and evaluating
at \(u=0\) makes their sum \(\Delta\). The constant term in
\(k\) does not affect the difference of the primitive and
its chord. A unit ramp on \([0,1]\) has integral \(a/2\).
For \(u\le a\) its primitive minus the chord is
\(u(1-a/2)-u^2/(2a)\); for \(u\ge a\) the difference is
\(a(1-u)/2\). Its maximum occurs at \(u=a(1-a/2)\) and
has value \(a(1-a/2)^2/2\). Differentiation in \(a\) gives
the maximum \(4/27\) at \(a=2/3\), including the endpoints
by continuity. The original interval has length two, so
the uniform residual is bounded by \(8\Delta/27\).
The exact upper number is \(848/2025<21/50\). Concavity
of \(h\) supplies a nonnegative residual. This checks (1).

## 2. Actual normalized free pair and triple

On the open path, a one-link change of coordinates can
remove an orthogonal coupling on the first edge. Repeat
with the next link using the already chosen frame there.
There is no cycle consistency condition on these rotations,
normalized Haar is preserved, and all outside fields remain
linear in the new coordinates.

For three links, conditioning the middle link makes the
endpoints independent normalized spherical tilts.
Integrating the endpoints gives exactly the two factors
\(Z(|b_0+\beta x_1|)Z(|b_2+\beta x_1|)\) in the middle
marginal. Absorb the affine chord for each axis into
the general four-vector field at the middle. The factors
left over have combined log residual in \([0,42/50]\).
For a tilted reference law \(\pi\) with gradient Poincare
constant \(1/3\), write the actual marginal as
\(\mu(dx)=e^{R(x)}\pi(dx)/E_\pi e^R\). Taking the variance
infimum over a constant center and bounding the energy
back by the actual marginal gives
\[
 \operatorname{Var}_\mu(F)
       \le e^{42/50} E_\mu|\nabla F|^2/3.
\]
The common normalizing factor cancels; only one full
range ratio is paid. With one endpoint, there is just one
residual, and the corresponding coefficient is
\(e^{21/50}/3\).

The gradient of \(F_j=E[f_j(x_j)\mid x_1]\) is
\(\beta P_{x_1}\operatorname{Cov}(x_j,f_j\mid x_1)\)
by differentiating the normalized tilted conditional density.
The PAIR1 linear tilt covariance bound \(I/4\) and
Cauchy-Schwarz in each unit tangent direction yield
\(|\nabla F_j|^2\le\beta^2\operatorname{Var}(f_j\mid x_1)/4\).
Square-integrable tests have this derivative since the
conditional and marginal densities are bounded relative
to Haar at fixed finite fields on the compact spheres.
Total variance gives the two adjacent squared norms at most
\(Q_2/(1+Q_2)\) with \(Q_2=\beta^2 e^{42/50}/12\).
The endpoint prediction is the composition through the
middle of one such map and the other adjoint, in the
actual marginals. Thus the unsquared endpoint norm is at
most \(Q_2/(1+Q_2)\).

The positive logarithm series gives
\[
 \log(61/40)>42/101+\frac{2}{3}(21/101)^3
                   =434616/1030301>21/50 .
\]
Consequently \(Q_2<(12/25)(61/40)^2=11163/10000<53/47\),
where the last cross multiplication is \(524661<530000\).
The endpoint norm is strictly below \(53/100\), hence
the lost fraction exceeds \(7191/10000\).
For one edge the same reasoning gives the actual pair odds
below \((12/25)(61/40)=183/250\), weaker than the
established \(9/16\) bound discussed in the provenance
addendum. These constants use the PAIR1 linear tilt inputs
and chord defect, and hold on the full reported interval.

## 3. Failure of closure under integrated tail messages

With the recipient-axis linear term canceled by
\(-h'(0)t\), the remaining nonlinear exponent after
subtracting its constant is
\[
 D^2\beta^2 g'(\beta^2)t^2+O(D^3)
\]
uniformly in \(t\in[-1,1]\). Indeed
\(h''(t)=2D^2\beta^2g'(\beta^2+D^2+2D\beta t)\)
and \(g\) is smooth near fixed \(\beta^2\).
For the normalized law the change in \(E(t^2)\) is
\(D^2\beta^2 g'(\beta^2)\operatorname{Var}_{\rm Haar}(t^2)\)
to leading order. The Haar moments \(E(t^2)=1/4\),
\(E(t^4)=1/8\) give variance \(1/16\).
For every fixed \(\beta>0\) this correction is strictly
negative for small positive \(D\). Symmetry of the
transverse directions makes their means zero and each
variance \(v=(1-E(t^2))/3>1/4\). Any one of these
coordinate tests has round-gradient energy \(1-v\),
so its Rayleigh quotient falls below three.
This checks the obstruction to preserving both sharp
linear tilt estimates after integrating a message. Its
fields are allowed in the path class, and no specific
Wilson exterior attainability is needed for this check.
The source confines (3) to the true free triple with
linear fields and does not multiply it along overlapping
triples.

## 4. Normalized prediction from exact two-step diameter

Integrating the middle of a two-edge path produces
\(K(x,z)=Z(|b+\beta x+\beta z|)\) with probability Haar.
Let \(F(s)=\log Z(\sqrt s)\). It is nondecreasing and
concave on \(s\ge0\) by \(F'=g/2\), with \(F(0)=0\).
The vector function \(\Phi(v)=F(|v|^2)\) is convex by
the covariance Hessian of a log moment integral.
For the \(m,a,c\) of source Section 4, convexity bounds
the denominator mean of the two logarithms below by
\(\Phi(m)\). Concavity of \(F\) bounds the numerator
mean above by \(F(|m|^2+|a+c|^2)\), since the average of
the two squared radii equals that argument. Decreasing
increments give \(F(s+t)-F(s)\le F(t)\). Thus the log
cross ratio is at most \(2F(|a+c|^2)\le 2\log Z(2\beta)\).
Interchanging one pair of arguments bounds the negative
of the log ratio by the same amount. Equality at
\(b=0,\ x=z=-x'=-z'\) gives numerator radii \(2\beta\)
and denominator radii zero. This verifies sharpness
of the uniform diameter, including zero coupling.

Here is a direct normalization check for the diameter-to-norm
comparison used in (5). For a positive joint kernel with
single-end factors, take any two normalized conditional
rows. Their likelihood ratio has values between \(l,u\),
with \(l\le1\le u\) and \(u/l\le e^\Delta\) by the
cross-ratio bound. Its expectation under the denominator
row is one. The total variation of the rows is at most
\((u-1)(1-l)/(u-l)\) by the chord bound on the positive
part. To maximize for a fixed \(C=u/l>1\), the numerator
after dividing by \(l\) is \(C+1-Cl-1/l\), so
\[
 \mathrm{TV}\le (\sqrt C-1)/(\sqrt C+1)
                     \le \tanh(\Delta/4).
\]
Identical rows give the zero case. The same argument applies
to the normalized reverse kernel, since the cross ratio is
unchanged by separate endpoint weights and row normalizers.
Each conditional prediction contracts oscillation by this
quantity. In the actual conditional path all fields and
integrated tail weights are strictly positive continuous on
compact spheres. The conditional kernels relative to the
actual marginals are therefore bounded continuous, the
operators are compact, and any nonzero centered prediction
norm is achieved through a nonzero eigenfunction of the
two-way operator. Its representative is continuous by the
integral kernel and the eigenfunction equation. Applying
both oscillation contractions to it, with nonzero
oscillation, bounds its eigenvalue by
\(\tanh^2(\Delta/4)\). This is the squared prediction
norm by adjunction. It checks the application of GLUE6j
(5) at 8a32c425f to the actual normalized path marginals.

For sites at distance \(n\), integrating each outside
tail separately changes only the univariate endpoint
weight. Eliminating the odd interior sites relative to the
left endpoint integrates independent single-site factors
given the retained sites. It makes \(\lfloor n/2\rfloor\)
two-step edges and, for odd \(n\), one final ordinary edge.
For any retained adjacent pair, integrating the rest of the
retained path produces two separate endpoint weights.
The diameter of the ordinary edge
\(e^{\beta x\cdot z}\) is at most \(4\beta\) since its
log cross ratio is \(\beta(x-x')\cdot(z-z')\).
Thus (5) follows by composing centered predictions along
the retained Markov chain with their actual marginals,
each intermediate centering being preserved. In particular
the two-step coefficient
\[
  c_\beta=(Z(2\beta)-1)/(Z(2\beta)+1)
\]
equals \(\tanh(\log Z(2\beta)/2)\).
For positive \(\beta\),
\(Z(2\beta)=E_{\rm Haar}\cosh(2\beta x_1)<\cosh(2\beta)\),
which gives \(c_\beta<\tanh^2\beta\).
The case \(\beta=0\) is independence.

For \(z=Z(2\beta)>1\), the positive series for the logarithm
gives \(-\log c_\beta=2\operatorname{atanh}(1/z)\ge2/z\),
so the even stride (6) yields the stated norm at most
\(\eta\). The large-\(\beta\) envelope follows from the
axial density \(2\sqrt{1-t^2}/\pi\) and
\(\sqrt{1-t^2}\le\sqrt{2(1-t)}\). With \(v=1-t\), extending
the integral in \(v\) to infinity gives
\(Z(2\beta)\le(2\sqrt2/\pi)e^{2\beta}
  \Gamma(3/2)/(2\beta)^{3/2}
=e^{2\beta}/(2\sqrt\pi\beta^{3/2})\).
The physical stride is bounded if the indicated scaled
quantity is bounded, with an additional rounding cost
of at most \(2a_*\).

At the upper benchmark coupling the positive-series
ratios are \(5.76/((j+1)(j+2))\).
The first four terms are exactly the listed values.
The next one is \(0.382205952<0.383\).
Multiplying the subsequent term bounds by their successive
ratios gives the bounds \(0.074,0.011,0.002\).
The listed terms sum to \(8.441904\); beyond \(j=7\)
the upper remainder is \(0.002(0.08)/(1-0.08)<0.001\).
Thus \(Z(2\beta)<9\) on the benchmark and \(c_\beta<4/5\).
All comparisons above are analytic and rational arithmetic.

## 5. Free Wilson time columns and score variance

CL (9087c4696, Section 2), CM (00187bb1d, Sections 1–3)
and CN (66889ec30, Section 4) supply the actual mixture
and its score. Source Section 5 uses consecutive
elementary cuts strictly after the reveal slice and before
the fixed return slice \(C\). Under either mixture
component the score densities use the same future bridge
given its current slice and \(C\). Propagating the mixture
density and its signed difference and then conditioning
on the output gives \(g_{i+n}=E[g_i\mid Z_{i+n}]\),
with the same parameters and actual joint law. Subtracting
the energies and using total variance proves (7) for
every valid stride. Bracket integration is linear and
retains the original histories and scores.

Fix one deterministic spatial color \(A\) and free its
links at each time in the contiguous interval \(T\).
Every spatial plaquette uses at most one free link.
A temporal plaquette has one spatial link on each of its
two times, at the same spatial positive position and
direction. Hence a face with two free links belongs
to a single column and connects successive free sites.
All other faces are fixed or contribute linear one-link
fields, including the temporal faces at the two boundaries.
All periods at least four prevent straddling a repeated
edge, and the fixed return slice prevents a free cycle.
The orthogonal rotations in Section 2 then turn the free
conditional law into independent open paths, one for each
color link.

The reveal readings at \(X\) and \(C\) are exterior
measurable. Disintegrating the Wilson law given this
exterior, and then conditioning its exterior distribution
on the earlier readings in either mixture component,
keeps the conditional open-column kernel intact for
almost every exterior under the prescribed mixture.
Every temporal link is in the exterior, so the column
rotations are fixed by it. Longer \(T\) means a smaller
exterior sigma-field for the same color and can only
increase \(V_i(A,T)\) by conditional variance monotonicity.

After \(H_{A,T}\) is fixed, the score depends only on
the input-time color links, and the output slice
reveals only the corresponding output-time links
in addition to the exterior. Conditional total variance
bounds the full loss (7) below by this further-conditioned
loss. Integrate each independent column except those two
times to use its actual endpoint marginal. The product
prediction has norm at most \(r\) on the centered
input product space. In detail the orthogonal
components centered on a nonempty subset \(S\) of columns
are mapped to orthogonal matching output components by
the tensor product of the centered conditional operators.
Each squared norm multiplier is bounded by \(r^{2|S|}\).
Their variances sum to \(V_i(A,T)\) after integration,
so (8) follows. A maximum over colors is valid for each
stride, with no addition of losses for different colors.

For \(T\) exactly the three times of a two-step stride,
the two endpoints are the boundaries of the free triple
and have only linear exterior fields; the refined (3)
is therefore allowed. For general \(T\), the
diameter bound applies to any two sites in the column,
with its actual tail messages. In particular at the
benchmark a stride of six has loss fraction at least
\(1-(16/25)^3=11529/15625>71/100\). These comparisons
refer to the corresponding exposed score variances,
which can differ as \(T\) changes.

## 6. Overlapping strides and missing exposure

Each \(L_i\) is a lower bound on \(E_i-E_{i+n}\).
The energies are nonincreasing, and a nonnegative
single-step decrement can appear in at most \(n\) of
these differences. Therefore the sum over starts is at
most \(n(E_0-E_m)\). The same counting applies to the
nondecreasing sequence \(E_i^{-1/d}\) while energies
are positive. Under (10), by convexity,
\[
 E_{i+n}^{-1/d}-E_i^{-1/d}
   \ge\frac{E_i-E_{i+n}}{d E_i^{1+1/d}}
   \ge\frac{c_D n a_*}{d}P^{-3/d}.
\]
Summing over the selected starts and using
\(a_*|\mathcal I|\ge\lambda_D P\) gives
\(n(E_m^{-1/d}-E_0^{-1/d})\ge
 (c_D\lambda_D/d)n P^{1-3/d}\).
Dropping the initial inverse energy after dividing by
\(n\) gives precisely the stated bound for \(J_D=E_m\).
If an energy vanishes all later energies vanish.
A single possibly cutoff-dependent positive stride is
used throughout this argument and must fit the available
interval and the count of starts in (10).

This checks the factor of \(n\) in the exposure
hypothesis, including overlapping starts and the ordered
returns. The column bound controls the variance remaining
after the common exterior is fixed, which can still be
small relative to the full CL energy. No estimate of the
strength of (10) is established. The running coupling,
physical stride and return conditions, and the native CI
sign remain separate open requirements. No dyadic
composition of the refined three-link estimate or
large-block shell claim is used in this audit.

## Literature provenance (tracker 2857)

The single-spin round-gradient Poincare inequality, spherical tilt
moment/covariance identities and Riccati bounds used by PAIR1
are established ingredients in Bhattacharjee, Bhattacharya and
Lockwood, [*Mass Gap of Four-Dimensional Lattice Yang–Mills Theory
for Every Compact Simple Group*, v4](https://hexagonmath.org/pdf/2610.00341v4),
Lemmas 122–123 and Appendix J. These inputs were independently
rederived in the PAIR1 research notes before this literature
provenance was recorded. The triple and column prediction estimates
and the CM/CN exposure
implications are the separate deductions considered here. No priority
claim is made for the single-spin inputs.

### Earlier two-spin estimate

R133 (two-spin consequence of R136 (2), master pin
d7ffb3e736f53d4be4593df95d4b3ca953b64973) already proves
\(\rho\le\min(1,\beta/4)\) for this normalized pair with
arbitrary fields, as also reviewed in R133r.
The same result is Lemma 23 of Leake and Li,
[*Beyond the Bochner Method: Optimal Spectral Gaps for
Block Dynamics of Spin Systems like the \(O(N)\) Model*,
arXiv:2611.05228v1](https://arxiv.org/html/2611.05228v1).
At \(\beta\le12/5\) its odds bound is \(9/16\) and its
source-score variance loss is at least \(16/25\).
PAIR1's \(123/125\) and PAIR1b's \(183/250\) are valid
weaker bounds from an alternate route. This provenance
corrects the description of the PAIR1b pair comparison.
The independently audited free-triple bound (3),
two-step diameter (4), and column score comparison
retain their stated validity and separate scope.
