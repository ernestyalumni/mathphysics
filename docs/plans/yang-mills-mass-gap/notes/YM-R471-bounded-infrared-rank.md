# YM-R471. From a bounded infrared eigenvalue count to a common physical band

Fix one returned November hierarchy as in R106. In every actual
character use the reconstructed Poincaré-covariant translation
representation. Use the original Wilson tori and matching of word
insertions. The proposed sufficient criterion permits a bounded
packet of soft states.

## Finite hypotheses

Normalize the positive physical transfer \(T\) by its top eigenvalue.
At temporal mesh step \(a\) put \(H=-a^{-1}\log T\) and
\(Z(P)=\operatorname{Tr}e^{-PH}\), with times in physical units.
Zero transfer eigenvalues do not contribute when both inter-slab
gaps are positive. Fix \(0<m<\Lambda\) and a finite integer \(D\).
On a common refinement of the actual cutoff and outer returns
require both conditions.

1. There are at most \(D\) eigenvalues of \(H\) in \([0,\Lambda]\),
   counted with multiplicity, uniformly in both regulators.
2. For each future word \(w\), place its matched insertion \(A\) in a
   slab of width \(\sigma\). Let \(C_{a,P}^w(d)\) be the ordinary
   reflected pair at a positive separated gap \(d\). On the same
   spatial graph, at the same mesh, coupling and \(A\), use a shorter
   time \(P'\) with \(2\sigma+d<P'<P\). Require
   \[
      \lim_{P\to\infty}\limsup_{a\to0}
      e^{-(\Lambda-m)(P-P')}
      \frac{Z(P')}{Z(P)} C_{a,P'}^w(d)=0 .                   \tag{1}
   \]
   The finite quantities use the corresponding rounded regulator
   values. Taking \(P'\) to be the rounded half period allows
   subexponential growth of the ratio times the shorter reading.
   The shorter reading uses the long-torus insertion and coupling.

Use the native matched fixed-period point returns of R152s and
the original unselected word return throughout. The public
smeared return by itself supplies no moving-point statement.
Apply these point returns to reflected gaps in an open interval about \(d\), with the separated
geometry of R106. The shorter rectangle in (1) need only obey a
one-sided bound.

## Positive measures of thermal energy differences

After absorbing the slab transfer normalization into \(A\), the trace
of the reflected pair gives
\[
 C_{a,P}^w(\tau)=\frac1{Z(P)}
       \sum_{i,j}|A_{ji}|^2 e^{-(P-2\sigma-\tau)E_i-\tau E_j}. \tag{2}
\]
Changing \(\tau\) changes the two powers of the same transfer by
opposite amounts, with the same insertion. Round the native word
anchors once and then perform exact lattice shifts and reflections
of the fixed block. Fold the whole finite stencil into that block
using the normalized step factors as in R152 section 2. Gauge
invariance under the boundary site rotations puts the folded
insertion on the physical space. At \(\tau=d\) this is
the mass of a positive measure \(\mu_{a,P}\) on \(\mathbb R\).
Each summand is at \(\Delta=E_j-E_i\), and changing the gap by \(s\)
computes its bilateral Laplace transform at \(s\).

On \(0<\Delta<m\), if either state lies above \(\Lambda\), then
the outer energy \(E_i\) exceeds \(\Lambda-m\). At the shorter
period the two labeled weights use identical \(A\) and inner
gap. Their factor for the time removed from the outer gap is
\(e^{-(P-P')E_i}\). The total mass in this band from all such
pairs is bounded by the expression in (1) inside the limits.
The remaining band mass lives on the at most \(D(D-1)/2\)
positive differences from the common list of low eigenvalues.

## Identifying the iterated limit

At a fixed outer period extract a converging list of low
eigenvalues in the compact cube \([0,\Lambda]^D\). Pad shorter
lists with zeros and sort. At the outer limit extract again.
Fix both cofinal choices from the word-independent spectrum.
Later extraction of a word measure preserves the chosen list
limits.

At fixed period, readings on both sides of \(d\) converge and
bound \(\int e^{\delta|\Delta|}d\mu_{a,P}\) for some
\(\delta>0\) within the separated interval. Use a smaller
\(\delta\) to allow for rounding. This gives tightness and
uniform integrability of the bilateral transforms on a smaller
interval, including when their arguments move by a quantity
tending to zero. Every weak accumulation measure has the
same transform there. The transforms extend holomorphically
to a strip, so the identity theorem and Fourier uniqueness
give a unique measure. Apply the same argument to the
fixed-period measures in the outer limit using the returned
readings on both sides of \(d\). For filter formulations these
compactness choices can be made by subnets.

In the unselected OS chamber the returned transform is the
transform of the positive energy measure of the word vector
with its reference delay. A change of gap origin contributes
a positive exponential weight on finite energy windows.
Let \(S\) be the positive differences of the final limiting
low list. For a test function compactly supported in
\((0,m)\setminus S\), the support is separated from the final
low differences. Eventually the fixed-period limiting low
differences avoid it, and at each such period the corresponding
cutoff lists eventually avoid it. Its integrals are bounded
in absolute value by its supremum norm times the discarded mass
bound (1). The unselected word energy measure therefore gives
zero mass to \((0,m)\setminus S\). The set \(S\) is independent
of \(w\).

## The boost excludes the remaining finite set

The open-band statement of R106 transports this exclusion to
the energy support of every actual character using the full
support of the resolution and the actual onto attachments.
If some joint momentum support contains \((E,\mathbf p)\) with
\(0<E<m\), Lorentz covariance puts its small boosts in the same
joint support. Along one axis their energies are
\(E\cosh s+p_\parallel\sinh s\), up to the sign of \(s\).
This function is nonconstant for \(E>0\), including at rest.
Small boosts stay in the open band and give an interval of
energies. The finite set \(S\) cannot contain that interval.
Every actual character thus has zero energy projection on
\((0,m)\).

## Scope and checks

There is no finite-regulator gap assumption between the first two
levels. The low list can include soft states and nearly degenerate
vacua. High states can also simulate small differences. A pair
\(M,M+x\) with \(0<x<m\) produces a transition in this band, and
an increasing marked entry can keep its weight fixed as time
grows. The shorter reading controls this mechanism without an
operator-norm bound on the renormalized word.

At \(P'=P/2\), a uniform upper bound on
\(\kappa=2\log Z(P')-\log Z(P)\) implies
\(Z(P')/Z(P)\le e^{\kappa/2}\). This is one way to bound the
normalization in (1). A bounded collision cost at growing time
does not imply the uniform count at fixed physical \(\Lambda\).

The tensor-network input would be a certified full count below
\(\Lambda\), including a bound on the omitted space, plus the
shorter reflected moments of the actual running Wilson
trajectory. A finite list of Ritz levels or a thermal retained
rank at growing time does not establish the count.

**Status.** Conditional author proof. Audit (2) on the actual
matching and sampled transfer, the moving-point return near
\(d\), and covariance in each character. Neither quantitative
hypothesis is established along physical running couplings.

## Review and pinned source checks

A Kimi K3.1 audit of `4f8c69ab` independently checked the positive
tail, bilateral uniqueness, common-list argument and boosts. Its
response digest was
`b11e034e41ab42d3c87ad473792c61c7cb3621c875091b45b8431b232afb01c3`.
Both audits require the exact shorter insertion and the two-sided
native point returns. A Codex source audit identified the
fixed-period point witnesses in `lean/YangMills/FiniteVolume.lean`
and the native final Wilson data and original unselected words
used by R152s. On the November pin R106 uses
`lean/YM/Phase/Mixture.lean` for continuity and full support and
`lean/YM/EveryPhase/Extension.lean` and `Projection.lean`
for the onto maps and physical projections. In
`lean/YM/Fields/Spectrum.lean`, `Action.placed` gives the
spectral covariance under the Lorentz dual, with the explicit
boost from `lean/YM/Mink/Boost.lean`. Only the conditional
implication and source interface are reviewed here. The needed
Wilson estimates remain unproved.
