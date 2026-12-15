# YM-R428c L6a. How much of the Wilson vacuum fits on a set of links?

## Statement and scope

Work on a periodic spatial cube of even side \(L\ge4\) in
four-dimensional pure SU(2) Wilson theory at equal space and
time coupling \(\beta\ge1\). Take the ordinary untwisted
transfer with half of the spatial action on each time face.
Represent its unit vacuum \(\Psi\) in the full tensor product
of the original link Hilbert spaces with probability Haar measure.
Gauss invariance is a property of the vector. The split below is
in that tensor product **before** any gauge fixing.

Choose a subset S of the links pointing in direction 1.
Require that no complete straight winding line is in S and
that in each layer of given first base coordinate at least
one such link is missing. Write \(m=|S|\ge1\). These restrictions
allow one link, or as many as \((L-1)(L^2-1)\) by omitting
one seam and one transverse reference site in every retained
layer. Permutations of the axes are allowed. Let \(\rho_S\)
be the reduced vacuum density operator.

There are finite absolute constants C and \(C_f\), the latter
depending on \(0<f<1\), for which
\[
 \|\rho_S\|\le(C\beta^{-3/2})^m,\qquad
 f(\beta^{3/2}/C)^m\le D_f(S)\le(C_f\beta^{3/2})^m.             \tag{1}
\]
Here \(D_f\) is the least Schmidt rank allowing squared
overlap at least f with the exact vacuum. Trial vectors need
not be invariant for the lower bound. Invariant ones suffice
for the upper bound. For every Rényi index \(1\le q\le\infty\)
including the von Neumann entropy,
\[
 S_q(\rho_S)=\tfrac32 m\log\beta+O(m) .                        \tag{2}
\]
For a single link the conventional twice-spin cutoff needed
for fixed squared fidelity is of order \(\sqrt\beta\).
The constants are uniform in L. The estimates apply also to
logarithmically growing beta on even tori. They give no
positive lower bound on a physical mass.

This is a proposed paper deduction. Background on the
role of the chosen tensor product in gauge entanglement
is given by [Donnelly](https://arxiv.org/abs/1109.0036).
For a change of variables in weak-coupling Hamiltonian
simulations see [Bauer et al.](https://arxiv.org/abs/2307.11829).
A change of variables can change the question in (1).

## 1. A spatial exponential moment in the time vacuum

Use \(G=\mathrm{SU}(2)\), \(\phi(g)=1-\mathrm{Tr}(g)/2\),
\(J_t=\int_G e^{-t\phi}\), \(V=e^{-\beta\sum_p\phi_p}\),
with p spatial plaquettes and \(\phi_p=\phi(U_p)\).
Let D be the product of one-link convolutions with
\(e^{-\beta\phi}/J_\beta\), and \(T=V^{1/2}DV^{1/2}\).
It has continuous strictly positive kernel, is positive
semidefinite by the nonnegative character coefficients,
and \(D\le I\). The top eigenvalue \(\lambda\) is simple
and \(\Psi>0\). T commutes with the spatial gauge group,
so \(\Psi\) is invariant and is also the physical vacuum.

There are \(E=3L^3\) links and as many spatial faces.
For an absolute constant \(c_0\),
\[
 \lambda\ge e^{-c_0 E},\qquad
 \mathbb E_{\Psi^2}V^{-1}\le1/\lambda.                         \tag{3}
\]
Indeed take the normalized indicator that each link lies
within angular radius \(\beta^{-1/2}\) of the identity.
Each Haar ball has mass at least \(c\beta^{-3/2}\).
The radial density is \(2\sin^2\theta/\pi\), which also
gives \(J_t\le C_0 t^{-3/2}\) for \(t>0\) by
\(1-\cos\theta\ge2\theta^2/\pi^2\). On the trial support
each spatial cost times beta is at most 8 and each
temporal cost times beta at most 2. In the quotient the
volume of each ball pays for the convolution normalization.
For the second part of (3) write \(B=\sqrt V\sqrt D\).
Then \(w=B^*\Psi/\sqrt\lambda\) is unit and
\(V^{-1/2}\Psi=\sqrt D w/\sqrt\lambda\).

For any family F of **distinct** spatial faces of types
12 and 13 we claim
\[
 \mathbb E_{\Psi^2}\exp[(\beta/8)\sum_{p\in F}\phi_p]
 \le e^{3c_0 |F|}.                                             \tag{4}
\]
We use the [R83k site-reflection proof](YM-R83k-weak-bridge-overlap.md)
and the [R83d curvature argument](YM-R83d-uniform-plaquette-curvature.md).
For background see [Biskup, §4.3](https://www.math.ucla.edu/~biskup/PDFs/papers/Prague-School.pdf).
Here the blocks are spatial and the total cost is controlled
in the vacuum itself, so no temporal block count occurs.

For clarity, the law \(\Psi^2 dU\) is reflection positive
through spatial lattice sites. On the periodic cylinder of
time length n integrate all temporal links. Each step
inserts the spatial gauge projection commuting with T.
The marginal at one time slice tends to \(\Psi^2dU\)
by the simple maximal eigenvalue and the trace-class
spectral expansion, or Hilbert–Schmidt expansion at
\(n\ge2\). Before taking this limit, condition on the
links in the two parallel reflecting site planes at
distance \(L/2\). The two half integrals have identical
weights after reflection and inversion on reversed
links. Each plaquette lies in a closed half and
boundary terms are common. Conditional Cauchy–Schwarz
gives the reflection inequality for functions on closed
halves, hence for their slice limits.

Tile by closed spatial unit cubes. Fix one orientation
and one parity of the transverse base coordinate of a
face. The template \(e^{(\beta/2)\phi_p}\) on a cube face
can be placed in a different cube for each selected p of
this class using the alternating reflected template.
Indeed in the transverse direction the same lower face
of the reference cube alternates between lower and upper,
covering one parity twice. A translation chooses the
specified parity. In the two longitudinal directions the
unit face interval fixes its cube index. When the template
is copied to every cube each face therefore appears at
most twice. The full product is bounded above by \(V^{-1}\).

For k occupied cubes the chessboard bound is the full
product expectation to the power \(k/L^3\). To see it,
divide the template by the \(L^3\)-th root of that
expectation. Maximize over assignments of this normalized
template and the identity, choosing a maximizer with
the fewest adjacent disagreements. Reflecting either half
of a maximizer again gives a maximizer, by the reflection
inequality. If a disagreement crosses a cutting plane,
the average number of disagreements in the two doubled
assignments is strictly smaller, as both seams now agree.
Thus a constant assignment maximizes, with expectation
one. This proof allows boundary overlap. Apply (3) and
then Hölder with four factors for the two orientations
and two transverse parities to obtain (4).

## 2. The largest Schmidt weight

Write the configuration as \((x,y)\) on S and its complement.
The graph of S is a forest. The spatial gauge group therefore
acts transitively on x, by choosing gauges at roots and solving
outward. The kernel
\[
 \rho_S(x,x')=\int\Psi(x,y)\Psi(x',y)\,dy
\]
is nonnegative and invariant under this simultaneous action.
Its row sum is constant. The constant function realizes
the norm by the Schur bound. In particular
\[
 \|\rho_S\|=\int\left(\int\Psi(x,y)\,dx\right)^2dy .             \tag{5}
\]
This identity is useful even when a trial basis is allowed
to optimize across all spins.

In each layer choose a spanning tree of the transverse
two-torus graph rooted at a missing link position.
For every selected position take the face going from
it to its parent, using the two direction-1 links and
the connecting transverse links. There are m distinct
faces F. With y fixed,
\[
 \int\exp[-(\beta/8)\sum_{p\in F}\phi_p]\,dx=J_{\beta/8}^m .
\]
Integrate selected vertices in decreasing depth. Only
the parent face is left at that step and its argument
is a fixed left and right translate of the chosen link
or its inverse. Missing parents are already fixed.

Weighted Cauchy–Schwarz inside (5), using this integral
and (4) for the reciprocal weight, gives
\(\|\rho_S\|\le J_{\beta/8}^m e^{3c_0m}\).
The sum of the first r Schmidt weights is at most r
times this. A trial vector of Schmidt rank r lies in
a fixed r-dimensional space on S tensored with the
complement. Projection gives the lower rank claim.

## 3. Electric weight and a sufficient basis

Identify each link with the unit three-sphere, with
\(-\Delta_e\) eigenvalue \(n(n+2)\) on twice-spin n,
multiplicity \((n+1)^2\). Keep one link x variable.
The equation \(T\Psi=\lambda\Psi\) makes this function
a positive mixture of \(e^{x\cdot a}\), with
\(|a|\le3\beta\). There are four spatial half-weights
and one temporal weight. Each quaternion trace is a
unit linear functional of x. The positive measure on a
can depend on the other links. Consequently
\[
 \Delta_e\log\Psi\ge-9\beta,\qquad
 2\|\nabla_e\Psi\|_2^2=-\int\Psi^2\Delta_e\log\Psi\le9\beta .
                                                                    \tag{6}
\]
Indeed the Laplacian of the log mixture is the average
of \(-3x\cdot a\) plus a nonnegative tangential gradient
variance. Smoothness and positivity justify integration
by parts. This step holds also at an open boundary
of degree no larger than four incident faces.

Let \(A_S=\sum_{e\in S}(-\Delta_e)\).
Then \(\operatorname{Tr}(\rho_S A_S)\le9m\beta/2\).
The spectral space \(A_S\le9m\beta/[2(1-f)]\)
retains at least f by Markov. Its rank is bounded by
\[
 e^{9m/[2(1-f)]}
 \left(\sum_{n\ge0}(n+1)^2e^{-n(n+2)/\beta}\right)^m
 \le(C_f\beta^{3/2})^m .
\]
The last sum is bounded by a Gaussian integral plus
a constant times its largest summand. The projector
commutes with all gauges. Normalizing the projected
vacuum finishes (1). The same Gibbs comparison for
\(A_S/\beta\) bounds von Neumann entropy from above by
\(9m/2+m\log(C'\beta^{3/2})\). Equivalently use the
finite-mean Gibbs variational inequality in this discrete
spectrum. The bound on the largest weight gives (2)
by monotonicity in q.

For one link the reduced density is scalar on each
left-right irreducible block, since gauges at its
distinct endpoints are independent. Keeping \(n\le J\)
has rank \((J+1)(J+2)(2J+3)/6\) and loses at most
\(9\beta/[2(J+1)(J+3)]\). Together with (1) this gives
the asserted order of J. The sufficient many-link
projector above is a total Casimir budget. It does not
require an independent rectangular cutoff on all links.

## 4. Consequence for adaptive compression

If a cut separating S from all other physical links
crosses b tensor indices of dimension at most d,
its Schmidt rank is at most \(d^b\). Count **all**
indices crossing the cut including any additional
projector or symmetry spaces. A sum of R such networks
has rank at most \(R d^b\). Thus its squared fidelity
cannot exceed
\[
 \delta=\min\{1,Rd^b(C\beta^{-3/2})^m\}.
\]
For bounded b per selected link and bounded R this
precludes a fixed index size at unbounded beta in that
architecture. Gauge-fixed variables, a conditional basis
depending on the complement, and reduced multiplicity
counts require a separate translation of the cut cost.

For a physical trial space all of whose unit vectors
obey this bound, put \(r=\lambda_1/\lambda\) on the
physical Hilbert space and use an isometry W into that
space of trials. At any positive integer k,
\[
 \|W^*(T/\lambda)^k W\|\le\delta+(1-\delta)r^k .
\]
This follows by separating the exact vacuum in the
Rayleigh quotient. It gives a relative vacuum deficit
at least \((1-\delta)(1-r^k)\) even if the gap is
unknown. Repeating the compression h times retains at
most \(\dim(W)[\delta+(1-\delta)r^k]^h\) of the full
physical trace at time kh, since the normalized
denominator is at least one. No uniform estimate
of r is used or inferred. In particular the global
rank guarantee in [L5b](YM-R428c-opencube-filtered.md)
on a different geometry does not settle the cost of
representing one vector on original links.
