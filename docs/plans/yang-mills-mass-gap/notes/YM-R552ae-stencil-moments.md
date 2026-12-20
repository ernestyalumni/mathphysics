# YM-R552ae. Absolute moments of the Wilson point stencil

## Result

On ordinary fundamental SU(2) Wilson tori, a fixed finite set of local
analytic stencils has comparable absolute moments of all fixed positive
orders, uniformly in their coefficients. This uses the R83d face estimate.
Under the November separated returns and spectral hypotheses below, even
the separated **reflected absolute** powers of a time difference of the
grade-four trace point diverge in the iterated lower limit.
A fixed physical smear with a growing number of sites is outside this proof.

## Labels

**Conjectured** for these paper deductions pending review. **Source-claims**
for R83d, R106 and the specified November construction inputs. All
continuum conclusions are implications. No measurement or Lean run.

## Evidence

### 1. A fixed finite set of link boxes

Use probability Haar and ordinary periodic weight
\(\exp[-\beta\sum_p(1-\tau(U_p))]\), \(\tau=\operatorname{ReTr}/2\).
All sides are multiples of four. Set \(b=\max(1,\beta)\) for \(\beta\ge0\).
The sole concentration input is
\[
  \sup_p {\mathbb E}\exp[\gamma b(1-\tau(U_p))]\le C             \tag{1}
\]
at one fixed \(\gamma>0\), uniformly in side and coupling. Apply
YM-R83d, *Uniform plaquette fluctuations*, “From total energy to one-face
tails,” for \(\beta\ge1\). Below one the cost is at most two.
Only sufficiently many polynomial moments for the specific powers and
stencils would be needed.

Use disjoint vertex boxes of fixed lattice sizes, each with all internal
links, embedded without identifications. Their number is bounded and their
placements may vary. Fix a spanning tree in each. Gauge its links to one,
writing \(H_j\) for the remaining links, \(1\le j\le m\), and
\(Z_j=\sqrt b\log H_j\) with the principal SU(2) logarithm in unit
quaternion coordinates. Ignore a Haar null cut locus. Then

* \(\sup\mathbb E|Z|^s<\infty\) for every fixed \(s>0\).
* The joint Lebesgue density of \(Z\) is bounded above by a common constant.

For the first fact each \(H_j\) is a based loop in a fixed rectangular
box. Its word is a product of a bounded number of conjugated elementary
faces or inverses. Indeed, commute successive steps on distinct axes
until grouped by axis, then cancel reversals. Each interchange uses one
square and stays in the box since each axis projection of the walk is
unchanged. Use the bi-invariant chordal metric, the triangle inequality,
\(|1-U|^2=2(1-\tau(U))\), and \(|\log U|\le(\pi/2)|1-U|\).
Apply (1) with no independence assumption.

For the density bound, condition one link on all others. Its exponent,
up to constants, is the scalar product of the unit quaternion with a
vector of length at most \(6\beta\), by linearity of each incident
plaquette trace in that link or its inverse. In a geodesic ball of
radius \(b^{-1/2}\) around a maximum, the drop is at most
\(6\beta/(2b)\le3\). Haar measure of this ball is at least
\(c b^{-3/2}\) by the \(\sin^2\) radial density. Thus each conditional
density is bounded by \(C b^{3/2}\), also after forgetting any subset
of the other links by conditional averaging. Expose all links except
the \(m\) original chords, then those chords in order. Their joint
bound is \((C b^{3/2})^m\). Multiplication on left and right by known
tree transports preserves Haar. The exponential chart at scale
\(b^{-1/2}\) has Haar Jacobian at most \(C b^{-3/2}\) per link.
This proves the second fact. For \(m=0\) only constants occur.

### 2. Uniform scale of a word

Take a fixed finite-dimensional complex space of real analytic functions
of the \(H_j\), quotienting out identically zero combinations. Gauge
invariant polynomials in the original SU(2) entries and their conjugates
give such functions by evaluation at tree gauge. Include 1. Choose a
basis \(f_i\) adapted to the descending subspaces of vanishing to order
at least \(d\) at the simultaneous identity. The intersection is zero by
analyticity and connectedness. Finite dimensionality gives a finite last
degree \(D\). Take \(f_0=1\) and all other orders \(d_i>0\).
The leading homogeneous polynomials \(P_i\) are linearly independent
by the quotient basis choice within each degree. Define
\[
    L_b(F)^2=\sum_i |a_i|^2 b^{-d_i},
    \qquad F=\sum_i a_i f_i .
\]
For every fixed \(s>0\) and \(\epsilon>0\) there are constants
\(C_s,c_\epsilon>0\) independent of all coefficients and placements with
\[
  \mathbb E|F|^s\le C_s L_b(F)^s,\qquad
  \Pr\{|F|<c_\epsilon L_b(F)\}\le\epsilon .                     \tag{2}
\]
Indeed \(b^{d_i/2} f_i(\exp(Z/\sqrt b))\) is bounded by
\(C(1+|Z|)^D\) on the log chart by Taylor expansion near zero and
boundedness elsewhere. This proves the upper estimate. For the lower
estimate normalize \(L_b(F)=1\). Along any sequence pass to convergence
of the unit coefficient vectors \((a_i b^{-d_i/2})_i\) and of \(b\)
in \([1,\infty]\). On compact balls there is uniform convergence to a
nonzero polynomial in the infinite case, or a nonzero real analytic
function in the finite case, by the chart near zero. The zero set is
Lebesgue null. For instance, use a nonzero real or imaginary component
and slice along one coordinate. A nonzero Taylor coefficient in that
coordinate is analytic in the others and nonzero off a null set by
induction, so the remaining one-variable zeros are isolated. Tightness
restricts to a compact ball up to arbitrary probability error. The density
bound and uniform convergence now forbid shrinking sublevel sets of
probability bounded below. This proves (2).

In particular for a **fixed** number of marks in such spaces, including
reflections, shifts and complex mixtures, and exponents \(s_j>0\),
\[
  \mathbb E\prod_j |F_j|^{s_j}\ \asymp\ \prod_j L_b(F_j)^{s_j}.    \tag{3}
\]
Use Hölder above and the union bound in (2) below. Each mark may first
combine terms with cancellation. Compute its scale **after** doing so.
The comparison also allows overlaps between different marks when their
individual representations satisfy (2). Constants depend on the spaces,
box sizes, number of terms in the product, exponents and (1).

### 3. The ordinary point and its filtered absolute powers

For the R545 trace token use the November ordinary insertion, with
\(N\) the cutoff and \(p\) the issued period index,
\[
 O= a_N^{-4}\operatorname{places}
       [\operatorname{scaled}(\vartheta_N^{-1})T_{N,p}^{-1}v].
\]
Assume the specified realization in the fundamental SU(2) law.
The grade, translated stencil and section map are fixed. All displayed
normalizations enter the coefficients in (2). No estimate on the
terminal inverse is used. Take the representative of the uncentered
trace or subtract a fixed multiple of the actual unit token. Let
\(g=O-\tau_t O\) for a fixed physical time \(t>0\), rounded to a
common lattice translation, with the original point strictly in the
future. Take a period large enough to fit both nodes and their
reflections with fixed positive margins, and then a cutoff large
enough that the two stencil boxes are vertex disjoint.

Define \(J^2=\sum_{i>0}|a_i|^2 b^{-d_i}\) in the one-box basis for
\(O\). In the two-box tensor basis, leading polynomials are independent
because the variables are disjoint. Thus \(L_b(g)^2=2J^2\).
Reflection including conjugation preserves the law and hence the moment
and small-value bounds at this same scale. Consequently for every
fixed \(s,u>0\)
\[
 \operatorname{Var}(O)\asymp J^2,\qquad
 \mathbb E[(\Theta |g|^s)|g|^u]\asymp J^{s+u}.                 \tag{4}
\]
Here variance uses modulus squared. Subtract the constant coefficient
for its upper bound. For its lower bound subtract the mean and use
(2), which retains all coefficients of positive order. The second
assertion is (3), including when the halves have positive physical
separation. For equal powers one can independently lower bound by
\((\mathbb E|g|^s)^2\) by reflection positivity applied after centering
\(|g|^s\). The same scale argument works for any fixed nonzero
zero-sum linear filter on distinct translated points, replacing 2 by
the sum of squared coefficient moduli. For a reflected product using
a different fixed translate of the same filter on one side, (3)
still applies.

### 4. Why the scale must diverge for the trace

Use the following returned inputs explicitly.

1. The ordinary one- and two-point readings tend to the unselected
   hierarchy, first in cutoff at each fitting period and then on a
   common outer refinement. Use moving nodes at **each fixed** positive
   separation. The unit deletes a slot in that hierarchy.
2. The trace is a reflection-fixed scalar for the separated table with
   translation and full Euclidean rotation covariance. Use the R106
   full-support character barycenter and the positive joint OS
   representation on the forward cone for a plant of this label.
3. The selected character has a strict drop in the time-axis two-point
   function somewhere. For example the November TraceTest short-distance
   input gives a positive limiting amplitude after multiplication by
   \(r^8\log^2(1/r)\) for the selected centered trace. Subtracting a
   fixed scalar unit changes only a constant in a homogeneous two-point
   reading. No selected asymptotic coefficient is assigned to the
   unselected law.

Write \(F(r)\) for the unselected time-axis two-point function at
separation \(r>0\). Each character has nonnegative difference
between the same two time readings in increasing order of separation.
Indeed plant at time \(d>0\) less than half the smaller separation and
use the nonnegative energy semigroup between the reflected plants.
The difference is continuous in the character by R106. Assumption 3
makes it positive on a nonempty open set, so \(F\) has a strict drop.

For \(r>2d\), \(y\in\mathbb R^3\), covariance and the joint
representation at that plant give
\[
 G(r,y)=F(\sqrt{r^2+|y|^2})
       =\int e^{-(r-2d)E+i k\cdot y}\,d\mu_d(E,k),\qquad |k|\le E .
\]
Here \(\mu_d\) is finite and positive. R106 gives the unselected
version by averaging the character measures. The positive margin
permits all second derivatives by exponential domination. At \(y=0\),
\[
  F''(r)+3F'(r)/r
    =(\partial_r^2+\Delta_y)G(r,0)
    =\int(E^2-|k|^2)e^{-(r-2d)E}\,d\mu_d\ge0 .
\]
Choose \(d\) separately as needed so this holds everywhere on \(r>0\).
Since \(r^3F'(r)\) is nondecreasing, at any \(r_0\) with \(F'(r_0)<0\),
\[
  F(r)\ge F(r_0)+\tfrac12[-r_0^3 F'(r_0)]
                         (r^{-2}-r_0^{-2}),\qquad 0<r<r_0.       \tag{5}
\]
This uses neither an infrared gap nor a diagonal limit of the lattice
data. A pure constant table would fail the strict-drop premise.

At finite regulator the absolute centered two-point reading of the same
token at **any** two translated nodes is bounded by
\(\operatorname{Var}(O)\le C J^2\) by Cauchy–Schwarz, including the
bilinear convention with no conjugate. The constant is independent of
the test separation \(r\). The ordinary mean has a finite return \(h\).
For any fixed \(r>0\) take first the cutoff and then the same outer
return in this inequality, writing \(p_k\) for that refinement. Then
\[
  |F(r)-h^2|\le C\liminf_{k\to\infty}\liminf_{N\to\infty}J_{N,p_k}^2 .
\]
Only now let \(r\downarrow0\) in (5). The right side must be infinite.
In particular (4) gives
\[
 \liminf_k\liminf_N
   \mathbb E_{N,p_k}[(\Theta |g|^s)|g|^u]=+\infty
                    \qquad(s,u>0).                               \tag{6}
\]
Restricting both powers to \(|g|>M\) on their own halves for any fixed
\(M\) still gives (6) by the joint high-probability lower bounds in
(2). In contrast, the signed reflected Gram reading uses only separated
ordinary insertions and can have a finite return. This is specifically
a failure of an absolute-power input to clipping at the point level.

### 5. Source checks

These are source readings, with the deductions recorded above. In the
following commands `S` denotes the November `OpenAI-YM-20261104` repository
and `N` the mathphysics notes directory relative to its repository root.

```sh
V=c1bb5a5566b2bad9d593980d470439f815895317
git show fac24ac5a:$N/YM-R83d-uniform-plaquette-curvature.md |sed -n '1,12p;41,48p'
git show fac24ac5a:$N/YM-R106-undecorated-phase-spectrum.md|sed -n '19,55p'
git -C "$S" show "$V:lean/YM/Lattice/Scale.lean"|cat -n|sed -n '21,31p;65,71p'
git -C "$S" show "$V:lean/YangMills/WilsonLattice.lean"|cat -n|sed -n '14,29p;54,65p'
git -C "$S" show "$V:lean/YangMills/WilsonLattice.lean"|cat -n|sed -n '28,54p'
git -C "$S" show "$V:lean/YM/Source/Local.lean"|cat -n|sed -n '85,106p;133,146p'
git -C "$S" show "$V:lean/YM/Source/Construction.lean"|cat -n|sed -n '35,58p'
git -C "$S" show "$V:lean/YM/Source/Construction.lean"|cat -n|sed -n '87,115p'
git -C "$S" show "$V:lean/YM/Source/Insertion.lean"|cat -n|sed -n '77,87p'
git -C "$S" show "$V:lean/YangMills/FiniteVolume.lean"|cat -n|sed -n '30,43p'
git -C "$S" show "$V:lean/YangMills/WilsonProof/NativeSupport/OriginalPointReturns.lean"|cat -n|sed -n '18,35p'
git -C "$S" show "$V:lean/YangMills/CorrelationHierarchy.lean" |cat -n|sed -n '144,198p'
git -C "$S" show "$V:lean/YangMills/WilsonProof/NativeSupport/IssuedBridge/OriginalTraceTest.lean"|cat -n|tail -51
git -C "$S" show "$V:lean/YangMills/WilsonProof/NativeSupport/IssuedBridge/OriginalPhaseContours.lean"|cat -n|sed -n '23,40p'
git -C "$S" show "$V:lean/YM/Euclid/Stress.lean"|cat -n|sed -n '44,48p'
git -C "$S" show "$V:lean/YM/TraceExtension/Centered.lean"|cat -n|sed -n '10,83p'
git -C "$S" show "$V:lean/YM/OPE/Compatible/Lines/Spokes.lean"|cat -n|sed -n '19,30p'
```

Scale line 69 fixes divisibility. WilsonLattice lines 20–33 and 54–57
give the action and ordinary product average. Local lines 85–106 and
134–146, Construction lines 42–51 and 99–111 and Insertion lines 77–87
give the fixed polynomial section, gauge invariance and exact placement
with the terminal inverse, as in R545 Section 1. FiniteVolume lines
33–42 and OriginalPointReturns lines 22–29 specify the two limits.
CorrelationHierarchy lines 145–158 and 177–197 define the trace and
selected test. OriginalTraceTest lines 56–66 explicitly use the
TraceExclusions input. OriginalPhaseContours lines 23–38, Stress lines
44–48, Centered lines 19–31 and 69–78 and Spokes line 28 identify
the adjoint, rotated scalar and covariance premises including the
unselected table. Use R106 “Joint spectral support” for the averaging
argument. These readings check the interfaces without independently
verifying the construction.

## Not done / not checked

**GAP:** There is no bound here for absolute tails of a genuine physical
smear, for clipping after conditional averaging, or for the visibility
of a soft band by bounded local past probes in R552ac. Even many
separated signed returns do not price the constants in (2) when the
number of stencils grows. A failure of this pointwise clipping route
does not refute W5, exclude another determining list, or decide a gap.

## Resume here

Audit (2) with near-canceling coefficients and (5) with the actual
unselected scalar. For a physical smear, test an independent sublattice
of links conditioned on its complement. The quantity to retain is
variation of the **sum** of all stencils using a link, allowing exact
discrete divergences to cancel before taking absolute values.
