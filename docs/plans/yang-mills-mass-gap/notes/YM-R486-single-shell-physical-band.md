# YM-R486. A single physical energy interval and growing marked lists

Use the returned unselected November hierarchy and matched
Wilson reflected readings of R106 and R471. Finite objects
remain positive marked thermal difference measures, with both
native returns in their stated order. This criterion needs
data in one fixed energy interval away from zero. The
quantitative inputs for Wilson theory remain open.

## 1. A single empty energy interval suffices

Fix \(0<a<b\). If every unselected future word has zero
energy spectral measure on \((a,b)\), R106's open-support
identity transfers this to the physical joint support of
every actual character. If a joint support contains
\((E,\mathbf p)\) with \(0<E<b\), boosts in one spatial
direction change the energy to
\(E\cosh s+p_\parallel\sinh s\), up to the sign of \(s\).
This continuous function is unbounded above, because at
least one of \(E+p_\parallel,E-p_\parallel\) is positive.
Starting from \(E<b\), its range meets \((a,b)\). Then
covariance puts the boosted point in the same support,
a contradiction. Every actual character has spectrum
disjoint from \((0,b)\). The endpoint \(b\) is permitted.

The R471 shorter-trace subtraction and R474 marked
readouts may therefore target one interval away from
zero. Very low energy transitions can be left unresolved
if they lie below the tested interval. The shorter-trace
bound for discarded transitions in \((a,b)\) still
uses \(\Lambda-b\) in its exponent.

## 2. Real-separation control of smoothed readings

Let two finite positive measures of the thermal differences
have \(\int e^{2\delta|x|}\) mass at most \(M\) each.
Their bilateral transforms differ by \(F\). Suppose
\(|F(s)|\le\epsilon<2M\) on \([-\delta,\delta]\).
Write \(A=\log(2M/\epsilon)\). On the upper half
strip \(|\Re s|\le\delta\) the function
\(F(s)\exp\{A e^{i\pi s/(2\delta)}\}\) has modulus
\(\le2M\) on the sides and the bottom. On a top
at height \(R\) its modulus is bounded by
\(2M\exp(Ae^{-\pi R/(2\delta)})\).
Let \(R\to\infty\) in the maximum-modulus estimate and
use the reflected strip for negative imaginary parts.
This gives
\[
 |F(it)|\le 2M\exp[-A e^{-\pi|t|/(2\delta)}].
                                                        \tag{13}
\]
For \(A>1\) and \(\Omega=(\delta/\pi)\log A\),
the difference of the two characteristic functions
is \(\le2M e^{-\sqrt A}\) on \([-\Omega,\Omega]\).

Take a nonnegative even kernel of mass one, with
finite first moment and Fourier support in \([-1,1]\),
for example a normalized fourth power of a rescaled
sinc. Dilate it to frequency window
\([-\Omega,\Omega]\). For \(f\) supported in a fixed
compact \(J'\), with \(0\le f\le1\) and Lipschitz
constant \(\le1/h\), this gives
\[
 \left|\int f\,d(\nu_1-\nu_2)\right|
 \le C_{M,J'}[(\Omega h)^{-1}+\Omega e^{-\sqrt A}].       \tag{14}
\]
The first term uses the first absolute moment of the
kernel for the smoothing error. Fourier inversion
of the smoothed test gives the second using
\(\|\widehat f\|_\infty\le |J'|\).
A finite grid on the real separation interval can
supply \(\epsilon\) by adding the grid radius times
a common derivative bound from the exponential moment.

## 3. Growing interval lists with controlled return

Fix a word and a compact interval \(J\subset(0,\infty)\)
with nonempty interior. The returned word energy
measure \(\nu\) is absolutely continuous there by
the boost argument in R471a. Write \(\nu_P\) for the
fixed-period native cutoff return and \(\nu_{a,P}\) for
the cutoff measure, at the same reference delay.
Assume a common exponential moment bound on the tail
of these returns. Let \(\epsilon_P\to0\) bound the
transform discrepancy between \(\nu_P\) and \(\nu\)
on the real separation interval. Native fixed-period
transform convergence is uniform on that interval
given the pointwise version and the common exponential
moment on a larger interval. For all sufficiently fine
cutoffs at each fixed \(P\), the direct discrepancy to
\(\nu\) is therefore \(\le 2\epsilon_P\). Allow a positive
floor in \(\epsilon_P\) if needed.

Suppose all but at most residual marked mass \(\eta\)
on \(J\) in the iterated limsup belongs to at most
\(K_P\) intervals of combined length at most \(s_P\),
where \(s_P\to0\) and \(K_P=o(\Omega_P)\).
Here \(\Omega_P\) is as in (13) using \(2\epsilon_P\).
Take a distance cutoff equal to one on the union
and taper to zero in its \(h_P\)-neighborhood for
\(h_P=[\Omega_P\max(1,K_P)]^{-1/2}\). Then
\(\Omega_Ph_P\to\infty\) and \(K_Ph_P\to0\).
Its support has length at most \(s_P+2K_Ph_P\) and
lies inside a fixed compact neighborhood of \(J\)
disjoint from zero. Absolute continuity makes its
mass under \(\nu\) tend to zero uniformly in the
selected intervals. Equation (14) makes the marked
mass of the selected intervals vanish in the same
limit. Weak convergence tested in the interior
gives \(\nu(\operatorname{int}J)\le\eta\). Requiring
the test for every \(\eta>0\) and word makes the
interior of the common \(J\) an empty energy interval.
Section 1 gives a gap up to the top endpoint of \(J\).

The interval count may grow slowly with the outer
return. The proof still fixes the outer period before
the cutoff limit. Small combined interval length alone
does not work for atomic empirical spectra, which fit
into a zero-length union whose count grows too fast.
The double logarithm in (13) sets a stringent precision
requirement. A certified comparison of bounded
Lipschitz readings can instead be inserted directly
in the taper argument.

## Source review and a direct comparison option

For the taper in §3, clip all selected intervals to \(J\)
and take their closures before forming the distance
cutoff. This can only enlarge their selected mass inside
\(J\) and keeps the total length bound. For each large
outer period \(P\) the cutoff estimates apply below its
own native threshold \(a_0(P)\). Thus no statement on an
arbitrary diagonal is used.

A direct bounded-Lipschitz error \(\xi_P\to0\) between
the same measures suffices if \(K_P\xi_P\to0\), by
taking \(h_P=\sqrt{\xi_P/\max(1,K_P)}\).
A uniform distribution-function error \(\xi_P\) on the
fixed neighborhood is stronger for this purpose: after
merging overlapping intervals, their total measure differs
by at most \(2K_P\xi_P\) using one-sided endpoint values.
The limiting measure has no atom there.

A separate Codex reading checked the open-support
transport and the complex-strip estimate. A Grok 4.7
Cursor audit did not verify the argument. Its proposed
obstruction involving support at \(E=b,\mathbf p\ne0\)
actually lies on an orbit that violates the assumed
empty interval. Full Lorentz covariance forbids that
point when the assumption holds. The lower spectral edge
can equal \(b\), for example for a massive orbit of rest
mass \(b\). Its complex-strip objections discarded the
analyticity or the compact Fourier support that the
proof assumes. Its list examples lacked the specified
native order or did not contradict the sublinear
count condition. No independent family acceptance is
inferred from that review.
