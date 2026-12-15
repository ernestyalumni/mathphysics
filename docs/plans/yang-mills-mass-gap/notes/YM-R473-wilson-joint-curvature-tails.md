# YM-R473. Joint curvature tails and local gauge charts on ordinary Wilson tori

Let \(s_p=1-\tau(U_p)\) for the ordinary periodic SU(2) Wilson
law of weight \(\exp(-\beta\sum_p s_p)\), with all sides
\(n_i\ge2\) in dimension \(d\). Write \(V=\prod_i n_i\).
For every deterministic face set \(F\) and \(0<\gamma<1\) the
proposed bound is
\[
 \log\mathbb E \exp\left(\gamma\beta\sum_{p\in F}s_p\right)
 \le 2^{d-2}|F|
 \left[C_d+\tfrac32(d-1)\log\frac1{1-\gamma}
                 +\tfrac{3d}{2V}\log\beta\right],\qquad \beta\ge1 .
                                                               \tag{1}
\]
For \(d=3,4\), the independent neutral pressure bound in R83d
would also give a form uniform in every \(\beta\) and all
periods with no \((\log\beta)/V\) term. Below is an elementary
proof with the displayed term, sufficient for logarithmic
running. The central estimates use the unconditioned ordinary
Wilson law, without a Gaussian approximation.

## 1. All-axis repetition for inhomogeneous coupling

Every plaquette belongs to \(2^{d-2}\) anchored unit cubes.
Let \(M_c=2^{-(d-2)}\sum_{p\subset c}s_p\), counting incidences
in the positively anchored cube notation. Their sum is the
full action \(S\). For a nonnegative pattern \(\alpha_c\), let
\(Z(\alpha)\) be the integral of \(\exp(-\beta\sum_c\alpha_c M_c)\)
and let \([b]\) denote the constant pattern with value \(b\).
Then
\[
             \log Z(\alpha)
        \le \frac1V\sum_c\log Z([\alpha_c]).                    \tag{2}
\]

Slice first in axis \(i\). The transfer slab between planes
at \(j,j+1\) owns all allocations to plaquettes crossing
those planes. Each transverse plaquette allocated by a
cube in that slab has a translated partner at the opposite
boundary with the same coefficient. Consequently the
within-plane weight assigned by this slab is the same
multiplication \(M_{b_j}\) at both ends, with \(b_j>0\).
A plane shared with the neighboring slab receives the
product of their respective multiplications. Let \(D_j\)
be the crossed kernel when the crossing links are all
identity. It is a product over transverse edges of kernels
\(\exp(-t_e[1-\tau(x_e y_e^{-1})])\) with \(t_e\ge0\).
For unit quaternions \(\tau(xy^{-1})=x\cdot y\).
The positive tensor power expansion proves that each such
kernel and the product are positive semidefinite.

Restoring and integrating crossing links averages the ordinary
site gauge action on one plane. This gives \(D_j\Pi\), where
\(\Pi\) is the Haar projection. The crossed kernel commutes
with this action and hence with \(\Pi\), so \(D_j\Pi=\Pi D_j\Pi\).
The slab operator \(K_j=M_{b_j}\Pi D_j\Pi M_{b_j}\) is
positive semidefinite and Hilbert–Schmidt. The cyclic trace
is the original integral. Schatten Hölder gives
\[
 Z(\alpha)\le\prod_{j=0}^{n_i-1}
        (\operatorname{Tr}K_j^{n_i})^{1/n_i}.
\]
The trace on the right exactly repeats slab \(j\)'s pattern
in this axis. Repeat in every other axis, preserving the
already-repeated restrictions. This gives (2). For a side
of length two the two slab boundaries have the same pair
of vertex planes; their crossing links and plaquettes have
different positive anchors. The same proof uses the
Hilbert–Schmidt trace pairing there. Odd lengths are
also allowed by the cyclic trace. This is the all-axis
ordinary application of the positive slab argument of R303.

## 2. The global pressure estimate

Fix the rectangular axial spanning tree. Its direction-\(i\)
nonwrap edges have all coordinates greater than \(i\) equal
to zero, with arbitrary earlier coordinates. Its edge count
is \(V-1\). After setting these links to identity by tree
gauge, the \(Q+d=(d-1)V+1\) chord variables are independent
Haar before weighting, where \(Q=(d-1)(V-1)\).

To exhibit \(Q\) independent plaquette variables explicitly,
eliminate each chord of direction \(i\) whose coordinates
greater than \(i\) are not all zero. Choose the largest
nonzero later coordinate \(j\) and the \((i,j)\) plaquette
immediately below the chord in that direction. Its two
\(j\) links are tree links, and its other \(i\) chord
is closer to the plane with all later coordinates zero.
Conditional on chord values already on that plane, these
plaquette variables can replace the other \(i\) chords in
increasing order of the sum of their later coordinates.
The remaining \(i\) chords are wraps. For a wrap with
nonzero earlier coordinates choose the largest earlier
nonzero coordinate \(k\) and the \((k,i)\) face immediately
below it in that direction. The two \(k\) edges of this face
are nonwrap. Their values depend only on the first set of
plaquette coordinates, since their base edges in direction
\(k\) are tree edges. The other \(i\) wrap is closer to the
straight based wrap, giving a second triangular substitution.
The resulting \(Q\) plaquettes are distinct. The first family
never wraps the later direction of its face, while the second
always wraps it. Each substitution is left or right
multiplication and possible inversion of a Haar variable.
Thus the \(Q\) face variables and \(d\) based wraps have
product Haar law.

For \(t>0\), the integral of \(e^{-t(1-\tau(U))}\) in one
SU(2) Haar variable is at most \(C t^{-3/2}\).
Use the scalar angle density proportional to \(\sin^2\theta\)
and \(1-\cos\theta\ge2\theta^2/\pi^2\) on \([0,\pi]\).
Dropping the other nonnegative plaquette costs yields
\(Z(t)\le(Ct^{-3/2})^Q\), here with a scalar argument
denoting the uniform bare coupling. For a lower bound
on \(Z(\beta)\), restrict all \(Q+d\) tree-gauge chord
links to Haar balls of radius \(\beta^{-1/2}\). Their
volume costs at least \((c\beta^{-3/2})^{Q+d}\).
Each plaquette then has angle at most \(4\beta^{-1/2}\)
by the bi-invariant group metric, and cost at most
\(8/\beta\). Consequently
\[
 \frac1V\log\frac{Z((1-\gamma)\beta)}{Z(\beta)}
 \le C_d+\frac32(d-1)\log\frac1{1-\gamma}
          +\frac{3d}{2V}\log\beta .                             \tag{3}
\]

For a deterministic set \(F\) take the set \(D(F)\) of
all cubes incident to at least one of its faces. It has
at most \(2^{d-2}|F|\) members, and
\(\sum_{c\in D(F)}M_c\ge\sum_{p\in F}s_p\).
Apply (2) to softening the cubes in \(D(F)\) by \(\gamma\)
and divide by the unsoftened integral. Its bound is
the \(|D(F)|/V\) power of the ratio in (3). The ratio is
at least one. This proves (1).

## 3. Bad clusters and charts in the running regime

For a common threshold \(s_p\ge r^2\), exponential Markov
gives a factor \(\exp(-\gamma\beta r^2+C_{d,\gamma}+
C_d\log\beta/V)\) per prescribed face. For \(\beta r^2\ge2\)
one may take \(\gamma=1-1/(\beta r^2)\). The resulting
leading exponent is \(-\beta r^2+O_d(\log(\beta r^2)+
1+\log\beta/V)\) per face. No independence of the marked
faces is assumed.

For faces connected by a shared link or vertex, every
connected set of \(n\) faces admits a depth-first walk of
length \(2(n-1)\) on a graph of bounded degree. A union
bound over starting faces and walks gives a probability
at most \(C_d V\exp(-c_d\beta r^2 n)\) for a bad set of
size \(n\), once \(\beta r^2\) is large and \((\log\beta)/V\)
is bounded. A component of size at least \(n\) contains a
connected set of size exactly \(n\). Thus a constant
multiple of \(1+\log V/(\beta r^2)\) bounds the largest bad
component with high probability.

The same argument applies to closed blocks with side
lengths between \(b\) and \(2b\) from a rectangular tiling.
Call a block bad when at least one of its faces is bad.
For any fixed collection of \(n\) blocks, choose a bad
face in each. There are at most \((C_d b^d)^n\) choices,
and each choice contains at least \(2^{-d}n\) distinct faces,
since any face lies in at most \(2^d\) closed blocks.
When \(\log b=o(\beta r^2)\), connected bad-block
components obey the same order bound on size. On a good
block, do tree gauge with paths that traverse the axes in
order from one corner. The two rooted paths for an edge
differ by sliding its final step past at most \(2(d-1)b\)
transverse steps. The resulting product of conjugated
plaquettes has angle \(O_d(br)\). This bounds each link
in that block's gauge, using
\(1-\cos\theta\ge2\theta^2/\pi^2\).

On a logarithmic trajectory with \(\beta\asymp\log V\)
take \(r=\beta^{-\eta}\), \(b\) of order \(\beta^\sigma\),
and \(0<\sigma<\eta<1/2\). Good-block charts have shrinking
radius. Bad-block components have at most order
\((\log V)^{2\eta}\) blocks with high probability. At
spacing \(a\) of order \(V^{-1/d}\) their physical diameter
tends to zero. These statements describe local charts with
independent gauges and rare connected components. They
give no bound on long-distance transport between charts.

## 4. A single global shrinking curvature chart misses typical fields

Choose \(c_dV\) pairwise link-disjoint plaquettes by a greedy
packing and mark one link in each. Conditional on all other
links, the marked link has a Haar law proportional to
\(e^{-t(1-\cos d(U,W))}\), with \(0\le t\le2(d-1)\beta\).
The marked plaquette angle is \(d(U,Z)\) for some \(Z\).
Fix a sufficiently small \(\theta>0\). The Haar mass in
\(B(W,3\theta)\setminus B(Z,\theta)\) is at least
\(c\theta^3\) uniformly in the centers. Its unnormalized
density is at least \(e^{-9(d-1)\beta\theta^2}\).
The normalized probability of a marked plaquette angle
at least \(\theta\) is therefore at least
\(c\theta^3 e^{-9(d-1)\beta\theta^2}\), since the normalizer
of the shifted density is at most one. The other marked
plaquette tests are measurable outside this one link.
Repeated conditioning gives
\[
 \Pr(\max_p\theta_p<\theta)\le
 \exp[-c_d V\theta^3 e^{-9(d-1)\beta\theta^2}] .
\]
For \(\beta=O(\log V)\) choose a fixed positive \(\theta\)
making the right-hand side tend to zero. This result is
independent of the Gaussian obstruction in R472.

**Status.** Author derivation with an independent Codex check
of the slab indexing and local tail step. R303 supplies the
operator repetition mechanism and R83d supplies the earlier
global pressure and even-period one-face bounds. R83k
uses related site reflections for a different marked event.
The neutral Wilson estimates above are local. They do not
supply the marked spectral concentration in R471a or the
physical mass gap.

## R473a exact odd- and even-torus control

Both CUDA devices produced identical 67,371,069-byte curvature
histograms. The ranks 22 and 14 give 4,194,304 and 16,384 distinct
curvatures. Each direct histogram passed the Bianchi, complement
and multiplicity checks. The Kimi exact plane contraction on ARM
agreed byte for byte with the direct reduction on all 496 canonical
rows. The row digest is
`96a7e5c31b67a7429d2be9be056bb6fc04245ba57894c2a3071e232c7d49985c`.
The CUDA histogram digest is
`9d2c4f4fe4ada38a58890048ab8208caca899c9ee2db695685dba88eb8a03b6f`.

The 96 axis comparisons gave 56 strict inequalities and 40
equalities. The 32 complete repetitions gave 24 strict
inequalities and eight equalities. Both odd-box spike
predictions passed. The raw histograms remain outside the repository.
The archived canonical rows are in the R473a evidence directory.
This Abelian control checks the positive transfer geometry and
arithmetic. It does not test the nonlinear SU(2) pressure estimate.
