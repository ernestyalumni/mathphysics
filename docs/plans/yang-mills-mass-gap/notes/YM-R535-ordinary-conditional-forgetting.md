# YM-R535. Annealed conditional decay in the ordinary Wilson law

Take the ordinary untwisted SU(2) Wilson law on a rectangular
periodic lattice and its exact straight factor-two coarse
observations \(W\). Let \(\bar\nu_\beta\) be the induced law of
\(W\) and \(\nu_W\) the conditional law of the fine variables.
Use the uniform small-curvature conditional inputs of R533 and
the ordinary coarse joint curvature estimate R509 (4). With
\(V\) transverse fine sites, assume \(\log V\le\theta\beta\)
for a sufficiently small constant \(\theta>0\) and \(\beta\)
large. No global small-curvature event is imposed on \(W\).

For bounded marks on distinct even planes, the conditional
part of their covariance has an annealed bound decaying
exponentially in time separation, without the fixed-distance
floor of R509 (2). The same comparison makes the full
conditional expectation of a plane mark approximable by
conditioning on a finite coarse time window. The ordinary
coarse prediction covariance remains a separate term.

## 1. Conditional slabs and completion of a good window

Keep the time direction first in the rooted parity forest:
its even-plane spatial trees are transverse, and every
odd site is attached by its incoming vertical link. On a
given even plane, the free rooted spatial variables together
with its fixed spatial coarse products represent the plane
with site gauges equal to the identity at the coarse roots
removed. For each complete coarse time slab, the Wilson
weight and Haar disintegration, integrated over that slab's
interior, give a positive kernel between these two adjacent
even-plane spaces. This follows by the slab factorization in
R488: fix the first crossing links with the middle site
gauges, and integrate the remaining crossings except the
already prescribed products at coarse roots. If \(W\) varies
with time, the endpoint Haar spaces and the adjacent kernels
may vary. The kernel is still strictly positive and conditional
on the rooted plane at an endpoint its neighboring slab
separates. This step uses only the positive densities and
the exact factorization, with no symmetric or positive
semidefinite transfer assumption at general \(W\).

Take a window \(I=[j,j+2k]\) of coarse even planes. Call it
good if every coarse plaquette within the window, including
the spatial plaquettes on its two endpoint planes, has angle
at most the threshold in R516. Complete such a coarse window
to a periodic coarse field by reflection at its final plane
and then at its initial plane. Spatial bonds are copied on
reflected slices and time bonds are copied with inverse
orientation. Repeat the resulting \(4k\)-periodic field twice
if using the strict period inequality in R533. Every coarse
plaquette in this completion is already in the window or is
a reflected transported inverse of one there. In particular a
change of temporal holonomy at the completion seam is allowed;
the assumed coercivity uses small curvature.

The exact fine conditional bridge with endpoints in \(I\)
uses only the prescribed coarse data of \(I\). It is therefore
identical to the bridge with those endpoints in the completed
field. Applying Section 1 of R533 to this completion gives
a comparison of the midpoint marginal with a fixed law
\(\mu_I\), at TV distance at most
\[
       \delta = C V \big((k+1)e^{-a\beta}+\beta e^{-ck}\big).    \tag{1}
\]
Here \(Q\) and its two boundary layers are chosen strictly
inside the good window, as in R533. That comparison uses
the stationary chart and arbitrary-exterior tail in the
completed field. Translation invariance in time is only
used later in R533 to identify a vacuum transfer. It is
unnecessary for this bridge comparison.

## 2. Contractions along a conditional bridge

Under conditioning on the terminal plane of a larger
time interval, the successive intermediate plane variables
form an inhomogeneous Markov chain. For a good subwindow
\(I=[j,j+2k]\), condition further on the plane at \(j+2k\).
The distribution of the midpoint, given its plane at \(j\)
and the terminal plane, is a mixture of the short bridges of
Section 1. Thus it is still within \(\delta\) of \(\mu_I\)
regardless of either the input plane or the terminal plane.
From the midpoint toward the terminal the transition
kernels depend only on the midpoint state and the terminal
condition. Total variation contracts through those kernels.
Hence replacing the plane at \(j\) incurs a TV row diameter
at most \(2\delta\) at any later plane after the midpoint,
until the final endpoint, for a fixed terminal condition.
The same argument works in reverse time, using the same
good-window comparison. Arbitrary bad windows can be
assigned row diameter one.

Choose disjoint windows with no shared plane, of spacing
\(2k+1\) coarse steps, on each arc between two marked planes
on a torus. The comparison at a downstream plane with one
endpoint held fixed contracts by the product
\(\prod_I c_I\) along that arc, where
\(c_I=2\delta\) on good windows and \(c_I=1\) otherwise.
This is composition of the transition kernels conditioned
on the same terminal state. If \(2\delta>1\), use the
trivial bound, though the parameters below have \(2\delta<1\).
For the opposite endpoint use the reverse chain. To vary
both endpoints, change them one at a time and sum the two
bounds. Positivity of all conditional slab densities ensures
that the comparison with intermediate choices of endpoints
is meaningful.

As a result, fixing one marked plane and varying its
configuration changes the conditional expectation of a mark
on the other plane by at most \(2\|g\|_\infty\) times
the sum of these products on the two arcs. This follows by
cutting at the first marked plane and using the two endpoint
changes of the same resulting bridge. Centering the first
mark and integrating yields the same bound for the absolute
conditional covariance with a constant times
\(\|f\|_\infty\|g\|_\infty\).

## 3. Ordinary probability of multiple bad windows

R509 (4) and the curvature threshold imply that for any
deterministic set of \(s\) distinct coarse plaquettes the
probability that all exceed the threshold is at most
\(e^{-h\beta s}\) for sufficiently large \(\beta\) and some
\(h>0\). Indeed a bad plaquette contributes a fixed positive
lower bound to \(1-\tau(W_P)\), and the per-mark prefactor
of the logarithmic moment grows at most as \(O(1+\log\beta)\).
For \(m\) distinct disjoint windows, choose one witness
plaquette per bad window. There are at most \(CV(k+1)\)
choices per window and the chosen plaquettes are distinct.
The union bound and the joint tail therefore give
\[
      \bar\nu_\beta(\text{all selected windows bad})
                     \le q_\beta^m,\qquad
      q_\beta=CV(k+1)e^{-h\beta}.                               \tag{2}
\]
No independence of the \(W\)-windows is assumed.
Expand the product of \(2\delta+{\boldsymbol1}_{\{I\ {\rm bad}\}}\)
over the \(n\) windows of any chosen arc, and apply (2).
Its expectation is bounded by \((2\delta+q_\beta)^n\).
Choose \(k=\lceil A\beta\rceil\) with \(A\) large enough
and \(\theta\) small enough. Then
\(2\delta+q_\beta\le e^{-b\beta}\) for some \(b>0\) independent
of the allowed geometry. If the arc lengths in coarse time
are \(r_1,r_2\), one can use at least
\(n_i=\max(0,\lfloor r_i/(2k+1)\rfloor-1)\) windows on
arc \(i\), avoiding the marked planes at its ends. Thus
\[
 \int |\operatorname{Cov}_{\nu_W}(f,g)|\,d\bar\nu_\beta(W)
      \le C\|f\|_\infty\|g\|_\infty
                          \big(e^{-b\beta n_1}+e^{-b\beta n_2}\big).
                                                                    \tag{3}
\]
For fixed \(\beta\) this is a true exponential bound in
time, after the initial length of order \(\beta\), and
contains no nondecaying term. Finite-width time bands can
replace marked planes by holding their endpoint planes and
using the two intervening arcs.

## 4. Localization of the exact coarse prediction

Let \(F(W)=\mathbb E[f\mid W]\) for a fixed plane mark, and
let \(F_R=\mathbb E[f\mid W|_{[-R,R]}]\) with \(R\) chosen
below half the coarse time period. This conditioning includes
every spatial coarse bond on both endpoint planes and every
temporal coarse bond inside the indicated slabs. The mark is
measurable in the rooted interior plane, with any prescribed
local \(W\) inputs also within the window. For two coarse histories
agreeing on this window the exact local bridge kernels agree.
Their expectations at the center can differ only through
the distributions of the fine endpoint planes, because
the conditional interior given those planes uses that same
bridge. Sections 1–2 bound the oscillation over all pairs
of endpoint values by the sum of contraction products on
the two sides of the center. Averaging over exterior coarse
histories and applying (2) therefore gives
\[
       \mathbb E|F-F_R|\le C\|f\|_\infty e^{-b\beta n_R},\qquad
       n_R=\max(0,\lfloor R/(2k+1)\rfloor-1).                   \tag{4}
\]
Also \(\mathbb E|F-F_R|^2\le2\|f\|_\infty\mathbb E|F-F_R|\).
This is a one-step local approximation of the conditional
prediction using the ordinary coarse law, rather than an
approximation conditioned on every coarse plaquette being good.

The law of total covariance gives the ordinary correlation
as the term in (3), with its sign retained, plus
\(\operatorname{Cov}_{\bar\nu_\beta}(F,G)\). The latter still
requires its own infrared estimate. On controlled transverse
sections (3) also replaces the floor in the separated
two-source effective Hessian bound of R509, by using bounded
local action scores and the time-band form of (3). This
argument does not take the infinite-transverse-volume limit
at fixed \(\beta\), justify iteration of the curvature estimate
through further induced actions, or identify a physical
continuum mass. Independent proof and source review are
pending.
