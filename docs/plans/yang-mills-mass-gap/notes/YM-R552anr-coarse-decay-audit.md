# YM-R552anr. Audit of the coarse-output decay criterion

## Verdict

**REVIEW accept, conditional**, for Sections 1–4 of R552an at
a84fa1b54. Its moment, semigroup and influence estimates are valid under
the explicit R552ak/al construction and common sensitivity and weak
Poincare hypotheses. Its coarse covariances are those of the actual
native output law. Neither an influence estimate nor a weak
Poincare estimate for that law has been established by this audit.

I checked the November sources at
c1bb5a5566b2bad9d593980d470439f815895317.
No hardware, Lean execution or archived measurement was used.

## 1. Shared field and finite-ring moment representation

The seed-cone requirement applies to every factor in each monomial
and to the two halves of every reflected, translated pairing. For the
aligned layouts of R552aj and R552al, it continues to hold at every
fixed integer delay \(j\ge0\) once the fitting periods are large.
The finite joint law is obtained from a single original Wilson field
followed by the sequence of forward kernels. RG/Block.lean 27–46,
63–74 and 109–130 exposes the conditional construction as independent
site-frame choices, bond choices conditional on the frames, and bond
noise. In particular it has conditional mass one. RG/History.lean
111–119 records signed and gauge symmetry on embedded centers; 149–150
records the probability kernel property, and 214–229 identifies the
steps and original bare Wilson start.

Conditionally on the fine field \(F\), a stop word on disjoint
seed cones is the product of the conditional means. Equivariance
carries the reflected/shifted stop word to the corresponding
reflected/shifted fine pullback, including complex conjugation
because the kernels are real. Thus the uncentered pair of stop words
has the same expectation as the reflected fine pair. For a finite
linear combination of separated words do this per summand pair.
Repeated sites across different summands are allowed. Subtract
the squared modulus of their common ordinary mean to obtain (1).
The stop covariance does not require separate reflection positivity
of a coarse transfer.

The fine pullback is bounded and supported inside a fixed future
box at fixed \(k\). The cut of R552y (1), (4) gives a positive
weighted exponential sum against the full finite physical transfer
spectrum, with nonnegative weights \(|A_{ij}|^2e^{-BE_j}/Z\).
It also applies to bounded measurable insertions: integrate
the mark inside its finite band to obtain the same insertion
kernel. For example, approximation on the finite Wilson marginal
in \(L^2\) proves the Gram readings by Cauchy–Schwarz, and insertion
kernel convergence follows by conditional Cauchy–Schwarz for the
bounded band kernel. The total mass equals the centered zero-delay
reflection norm, hence is at most \(B_k^2\) by ordinary
Cauchy–Schwarz when the uncentered magnitude is bounded by \(B_k\).
The spectral variable \(x=e^{-t(E_i-E_j)}\) is strictly positive
and can exceed one.

For a polynomial of degree \(d\) and \(z>q\), its tail contributes
at most \(C(P,z)z^{2d-r}C_{b_k}(r)\) for each fixed integer
\(r>2d\). The ordered upper return is taken with \(k,d,r,z\)
all fixed. Under (2), sending \(r\) to infinity annihilates
this upper bound, even with the polynomial prefactor in \(r\).
The main part contributes at most \(B_k^2\max_{[0,z]}|P|^2\).
Take \(z\) down to \(q\). This gives (3) without requiring a
coarse transfer representation or placing the finite thermal
ratios below one. For the two terms of (4), move the monomial
translates onto the bounded-probe half by invariance, and apply
the reflection Gram inequality to that half and the original word.
Apply the inequality to the approximation error and translated
native word directly. Centering contracts the reflection seminorm,
since the constant 1 has norm 1 and its Gram pairing is the
ordinary mean. The signed separated returns identify the other
norms with the native returned vector and its translates.
The polynomial approximation of a continuous function on the
complement of \([0,q]\) comes first at fixed \(k\); only then
may the replacement error tend to zero. This also excludes
centered fixed vectors, provided the determining family conclusion
of R552al holds.

## 2. Conditional resampling and the weighted norm

The positivity and continuity needed in Section 3 hold on the
actual finite native output tori \(k<N\). To see continuity
even if the frame branches at the preceding level are only
measurable, use RG/Block.lean 63–74 and 109–130. For fixed
fine configuration and tag the normalized noise density is
positive and continuous in the coarse values. It is bounded
above and below by positive constants at any particular finite
regulator and is mixed with nonnegative tag masses summing to
one. Dominated convergence under the preceding probability law
therefore gives a strictly positive continuous coarse density
against probability Haar. Its conditional densities on any
cube follow by normalizing a continuous positive marginal and
depend continuously on the exterior. Compactness makes the
finite integrals uniform in that exterior. Gauge equivariance
of the cube laws follows from the original equivariance.
This fills the continuity detail used in (11). It requires
the positive continuous noise of the actual kernel, or an
equivalent continuity assumption for other laws.

For starts differing in \(V_x\), couple the conditional \(V_y\)
resamples. With matching resampled cube values, the two results
differ in \(V_x\setminus V_y\) only. On the complement of that
coupling event, replace the differing exterior first, then the
resampled values, at total cost at most
\(\mathrm{osc}_x(f)+\mathrm{osc}_y(f)\).
Thus (6) follows including overlap and regardless of any
possible disagreement in fine inputs. If \(V_x\subseteq V_y\)
the exteriors agree, permitting a perfect conditional coupling.
No coupling of configurations at different times is needed
for this single-step inequality.

Let \(M\) be the number of cube bases and \(o_x=\mathrm{osc}_x(f)\).
The uniform update \(K=M^{-1}\sum_yP_y\) satisfies componentwise
oscillation majorant
\[
   o(Kf)\le (I+C^{\mathsf T}/M)o(f),\qquad C_{yx}=c_{(y,x)}.
\]
Indeed the summation index of the input oscillations is the
resampled cube \(y\). For \(w_x=\exp(\eta D(x,Z_f))\), the
weighted sum of the column indexed by \(y\) is bounded by
\(w_y\sum_xc_{(y,x)}e^{\eta D(x,y)}\le n^4Qw_y\).
Consequently
\[
    \|o(Kf)\|_{1,w}\le(1+n^4Q/M)\|o(f)\|_{1,w}.
\]
The Poisson parameter for \(T_s\) is \(sM/n^4\);
its generating function converts the factor
\(1+n^4Q/M\) exactly into \(\exp(Qs)\).
Initially the weighted norm is at most \(|Z_f|O_f\);
this proves (7) with precisely the displayed normalization.
Since convex averaging preserves the range of a real function,
\(o_x(T_sf)\le O_f\), and the unweighted sum of the squares
is bounded by \(O_f\) times the weighted sum. This proves (8).
For complex functions, use real and imaginary parts; the
constant changes by a universal factor.

The covariance identity in (9) uses orthogonality and
\(|u-P_yu|\le\mathrm{osc}_y(u)\) pointwise. The residual for \(g\)
vanishes if \(V_y\) misses its support. For \(y\in Z_g\) use
\(w_y\ge e^{\eta d_*}\) in (7).
Projection self-adjointness gives
\(\frac{d}{ds}\mathrm{Var}(T_sf)=-2\mathcal E(T_sf)\).
Apply (10) and (8) to obtain (11) by an integrating factor.
The semigroup on bounded continuous invariant functions
preserves that space by the conditional continuity above and
uniform convergence of the finite Poisson series.
Integrating \(\frac d{dv}\mathrm{Cov}(T_vf,g)
=-\langle T_vf,Ag\rangle\) and applying ordinary
Cauchy–Schwarz to the endpoint gives (12).

For a fixed support box, \(s_f\) is uniformly bounded using
the lower physical cube size \(\ell_-\). When the supports
are separated by physical distance \(r\) on a fitting torus,
the bases are separated by at least \(r/\ell_+-2\) in the
normalized max-distance (a fixed allowance for link endpoints
can be added). Choosing the time \(s\) in the note gives
exponents \(\omega s\) and \(\eta d_*-Qs\), each at least
\(mr\) up to a fixed additive constant because \(Q_*\ge Q,\omega\).
The first term of (11) contributes to (12) with exponent
\(\omega s\) after the square root. The defect vanishes only
when the ordered return of the defect at this fixed level
is zero. These estimates do not give an ordinary variance bound
uniform in the replacement level.

## 3. Interaction norm and two stress checks

For fixed exteriors, subtract the conditional Hamiltonians at the
two exterior values. Interactions with no site in the resampled
cube contribute constants only. Only those whose supports meet
both \(V_y\) and \(V_x\setminus V_y\) contribute to the oscillation
of the energy difference in \(V_y\). Each contributes at most
four times its supremum norm. For the interpolating normalized
probability law, event probability derivative is minus the
covariance of the event indicator and this energy difference.
By the variance bounds for a bounded variable and an indicator,
the magnitude is at most one fourth the difference's oscillation.
Integrating along the unit interval yields (13) in total-variation
probability convention (supremum over events).
The estimate remains valid for arbitrary exteriors.

To check the prefactor directly, on two spin variables with
interaction \(J s_xs_y\) and differing exterior sign, the
conditional event probabilities for \(s_y=+1\) differ by
\(\tanh|J|\le |J|\). This example tests the constant 1 in
(13) rather than a possible factor two or a half. The bound is
asymptotically sharp as \(J\) tends to zero.

For far cubes, write any point as a cube base plus offset in
\(\{0,\ldots,n-1\}^4\). The two offsets differ by at most
\(n-1\) in max-distance, also with periodic distance.
An interaction meeting both cubes must therefore have
diameter at least \(\mathrm{dist}(x,y)-(n-1)\). Count it
by any of the \(n^4\) sites in the resampled cube, which
upper-bounds its total price by \(n^4 L_\alpha\)
times the displayed exponential tail. This argument tolerates
overcounting interactions. A periodic shell has at most
\((2(m+1)n+1)^4\) bases. Normalization by \(n^4\) leaves the
factor \(n^4L_\alpha\) from the interaction price.
Extract \(\exp(-2\alpha n+4\eta)\) from the \(m=3\) term.
When \(\alpha n\ge 2\eta+1\), the residual series is bounded
by \(\sum_{m\ge3}(m+1)^4e^{-(m-3)}\), a finite universal
constant. The close shells have at most \(O(n^4)\) bases
and sensitivity at most one. This reproduces Section 4.
For a finite-range interaction of diameter \(<n\), the far
contribution is identically zero even if its strength diverges.
In contrast, without locality a uniform sensitivity of constant
order on each remote cube produces an unbounded weighted sum
as the fitting period grows. Merely knowing \(c_{(y,x)}\le1\)
does not establish (5).

The note at the reviewed pin has a minor rendering defect in
its first two paragraphs (a tab and a split notation for
\(k\to\infty\) and \(\nu_{k,N,p}\)). The intended formulas
are unambiguous from the sections below.

## Scope

Acceptance is conditional on the identified construction and seed
geometry, the common weak-block and sensitivity hypotheses, and
the determining family. A separate extension can tolerate
nonzero returned weak defects under a quantitative comparison
with replacement costs. No weak-block inequality at the issued
parameters follows from conditional resampling or locality alone.
