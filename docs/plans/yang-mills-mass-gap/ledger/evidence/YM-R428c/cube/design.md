# YM-R428c C2. A non-Abelian electric contraction on the 24-link slice

## Preregistration

Extend the fundamental-pair count in C1 with higher SU(2) irreducible
representations. On the periodic spatial graph of side two there are
eight sites, 24 positive bonds and two distinct parallel bonds on
each edge of a simple cube. Sum the complete gauge-invariant transfer
trace with magnetic coupling exactly zero. Retain all eight electric
flux sectors separately. This exercise does **not** turn on the
spatial Wilson action and does not evaluate a physical-aspect seed.

Three sets of integer link weights are registered.

1. Raw ranks at twice-spin K=0 through 9, with weight 1 at every
   retained label. Dimensions before Gauss projection at K=3,4,5,8,9
   are 30,55,91,285,385. The K=1 sector ranks must agree with C1.
2. Directional controls at K=3,5. Give label i the weight
   2^(K-i) on both x links of a pair, 3^(K-i) on both y links
   and 1 on both z links. The sectors must follow the direction
   as well as the Hamming weight of the flux.
3. Temporal beta in {.545,2.3898,4}, period q in {2,4,6,8,12,16}
   and K in {5,9}. Also use K in {1,3,4,8} for beta=2.3898 at
   q=2,6. Use the H canonical integers h_i=floor(Q a_i(beta)),
   Q=10^45, a_i=I_{i+1}/I1. Both H readers must agree.
   Use S=10^22 and an integer weight floor(S (h_i/Q)^q) at every
   link. Divide each sector by S^24. A zero rounded weight simply
   drops that term. Compare q with 2q for q=2,4,6,8 on both main
   caps. Evaluate the H-independent electric spectrum formula for
   the first nonconstant eigenvalue a_1^2, with multiplicity 12
   as in C1. It is a control for this spatial graph at s=0 only.

## Calculation

At each vertex use the multiplicity of the trivial representation
in the tensor product of the six incident labels. Each link label i
carries its assigned weight exactly once. A seam in direction r
uses the four positive r bonds starting at coordinate one. Sum
their labels modulo two. Use bits x=1,y=2,z=4. Obtain all eight
sectors by the inverse sign transform of eight twisted evaluations,
or the equivalent four values by cubic symmetry in isotropic cases.
Never assume equality across directions for the asymmetric controls.

One CUDA realization fuses parallel pairs by Clebsch-Gordan rules,
uses the trivalent invariant tensor at each site, and contracts
the two square layers. A separate model family should implement
a CPU reader by vertex-character integration at Gauss-Chebyshev
nodes of the second kind over finite fields. With degree at most
6K per site, N=3K+1 nodes suffice. Use primes below 2^26 with
2(N+1) dividing prime minus one. Reconstruct via Chinese remainders
with product strictly exceeding the product, over all 24 links,
of sum_i (i+1)^2 w_i. Verify distinct primes, integer range,
all residues and the independent sector totals. Keep every sector
including zeros. Allow algebraically identical rearrangements such
as forgetting high zero weights. The CPU may cache symmetries
only when they hold. The two GPU outputs should agree byte for
byte. Use one nice CPU thread per device and separate short-lived
claims. CPU checks may run on the Mac mini if available. If not,
run them on one niced desktop core. Build outside the worktree.

## All-spin tail and decisions

Let A be H's upper for sum_{i>K} (i+1)^2 a_i and
r=(h_{K+1}+1)/Q. The proposed upper on the fractional loss of the
untruncated trace at q is
  delta = 24 [ A r^(q-1) + (D_K-1)(1/S+q/Q) ] .
Prove it directly for magnetic coupling zero, using a deleted link
of the positive q-step electric convolution. The total retained
trace B is a lower bound, and B/(1-delta) is an upper when delta<1.
For every sector use its retained value as a lower bound and add
the entire omitted mass as an upper allowance. Otherwise withhold
the upper. Report both absolute moments and the purity interval
[B_2q / U_q^2, min(1,U_2q / B_q^2)], with U the respective uppers.
Decide strict pass, strict fail, or undecided at costs 1/45, 1/80
using the alternating exponential partial sums at degrees 9 and
10 for exp(-1/d). All decisions use exact arithmetic. Compare
precisely matched cases across K. The gap is a separate observable.

## Predictions and faults

1. Every K>=1 rank is positive in every sector. At K=5 the full
   physical rank exceeds 10^20 even though the link dimension is 91.
2. The first passing q for beta=.545 on the main grid is 2 at both
   thresholds for K=9. For beta=2.3898 expect 6 at 1/45 and 1/80.
3. At beta=4 the 1/45 comparison fails at q=8 for K=9.
4. At beta=2.3898 q=2 the K=9 total lost fraction upper is below
   10^-9. At K=5 it is above 10^-6. The K=9 full trace lower
   exceeds the K=1 upper or the latter upper is inconclusive.
5. At beta=2.3898 q=6 the K=5 and K=9 retained traces differ
   relatively by less than 10^-12 with the K=9 value as denominator.
6. Each q-to-2q comparison has the same strict decision at K=5
   as at K=9, except where a bound withholds the decision.

Reject at least an altered seam (both bonds instead of one),
a changed invariant multiplicity or fusion cutoff, an x/y swap
on the directional controls and a changed modular residue.
Document hardware failures or errors and corrections. No threshold
changes after observing results. Before program reliance require
a separate reduction of the modular outputs and tail decisions
as well as the distinct tensor contraction.
