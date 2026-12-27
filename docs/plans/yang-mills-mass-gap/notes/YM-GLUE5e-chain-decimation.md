# YM-GLUE5e. Static domination at any theta < 1 on a chain

Paper proof, December 23, 2026, Codex PI with independent Codex reader.
Depends on GLUE5d 6b337828f, particularly its threshold-free Section 8.
Extends the raw single-site chain case of GLUE5 from theta=0 to any
fixed theta<1, with sufficiently small static simultaneous bad-pin z.

## 1. Good-boundary core comparison

Let a strictly positive local Gibbs law have conditional site rows
gamma_x satisfying the raw comparison

    TV(gamma_x(.|u),gamma_x(.|v))
       <= sum_{y with u_y != v_y} c_xy

when both pin configurations are good. Assume the OUTGOING sum
max_y sum_x c_xy <= theta<1. Assume also
P(all sites of A bad)<=z^|A| for every distinct-site set A.

In a finite interior Omega write mu_u for its conditional law given
exterior u, B_Omega for the number of original bad sites inside
Omega, and b_Omega(u)=E_{mu_u} B_Omega. Call a boundary good
for this test if b_Omega(u)<=eta. The use of a COUNT instead
of the probability of any bad site avoids another volume factor.

If the core U is at graph distance at least L from Omega^c, and
u,v are two good boundaries, then

    TV(mu_u restricted to U, mu_v restricted to U)
       <= (|partial Omega| theta^L + 2 eta)/(1-theta).    (1)

Here partial Omega contains exterior vertices that have an
interior neighbor. To prove (1), run rate-one-per-site paired
internal heat baths, initially with marginals mu_u,mu_v.
Both marginals are stationary. At each update use maximal
coupling of the two actual conditional densities. With
d_x(t)=P(X_x(t)!=Y_x(t)), nonnegative C=(c_xy) on interior
sites, a_x=sum_{outside y}c_xy, and
r_x=mu_u(x bad)+mu_v(x bad), the single update equation gives

    d'(t) <= (-I+C)d(t) + a + r.

When both pins are good use their row comparison; otherwise
TV<=1, charged to the sum of the two bad indicators. The
marginals make r constant in time. Measurable maximal coupling
exists for the conditional densities. In the column-sum norm,

    ||C||_1<=theta, ||a||_1<=|partial Omega| theta,
    ||r||_1<=2 eta.

Comparison with the positive semigroup yields a decaying
initial term and the limiting upper vector sum_{j>=0} C^j(a+r).
For x in U, (C^j a)_x vanishes for j<L-1 by graph locality.
Sum over the core, use the two geometric series, and let time
tend to infinity. TV of the core laws is at most the sum of
the coupled mismatches for every t. This proves (1) with the
outgoing influence assumption, without positing a stationary
joint coupling or a uniform escape estimate.

## 2. Static domination of bad-boundary tests

Take disjoint interiors Omega_i with no graph edge between
different interiors. They may share frozen exterior neighbors.
Given the exterior of their union, the interiors are
conditionally independent, and each b_Omega_i depends only
on its boundary in the common exterior. Therefore

    E product_i b_Omega_i = E product_i B_Omega_i
                         <= z^m product_i |Omega_i|.

The inequality expands the counts, selects one distinct
site from each interior, and uses simultaneous static
domination. Markov's inequality on the product gives

    P(all m b_Omega_i>eta) <= product_i (|Omega_i| z/eta). (2)

This is an unconditional estimate, not a bound after arbitrary
conditioning on histories.

## 3. Arbitrary good influence below one on chains

Let the original graph be the line, or a periodic chain of period a multiple of 2L
in a transfer representation. Retain every Lth
site. Integrating the removed intervals preserves a strictly
positive nearest-neighbor Gibbs specification on the retained
chain: each eliminated connected interval has only its two
retained endpoints as pins. The same holds on an infinite
stationary Markov chain, whose coarse transition is K^L.

For retained site i take Omega_i to be the open interval
between its neighboring retained sites. It has 2L-1 original
sites and two exterior endpoint pins. The central variable
is at original distance L from the pins. Declare its coarse
pin good when b_Omega_i<=eta. Equation (1) gives

    delta_c <= (2 theta^L + 2 eta)/(1-theta).

For any set of m retained centers select its largest parity
subset with at least ceil(m/2) centers. Their interiors are
disjoint and nonadjacent, with at most shared frozen endpoints.
By (2), if (2L-1)z/eta<=1, the coarse simultaneous bound has
parameter z_c<=sqrt((2L-1)z/eta).

For an explicit choice set delta_0=z_0=1/100. Choose L>=1 and
eta>0 such that

    2 theta^L/(1-theta) <= delta_0/2,
    eta <= delta_0(1-theta)/4,
    z <= eta z_0^2/(2L-1).

These choices give a strictly positive permissible z for each
fixed theta<1. They ensure delta_c<=delta_0, z_c<=z_0.
GLUE5d Section 8 (14) with degree two then gives the
joint separated incident-open budget

    epsilon_c=2 delta_c-delta_c^2<=.02,
    b_c=2[4z_c+epsilon_c+2epsilon_c/(1+epsilon_c)]<=.2.

The conditional replica sign graph is a line with pair
interactions. Connection between retained sites at index
distance n requires each edge of its unique path open.
Select the first n path vertices at spacing four, obtaining
ceil(n/4) centers of mutual distance>3. GLUE5d joint
incident-open estimate and replica covariance identity imply

    |Cov(f(X_0),g(X_(nL)))|
       <= osc(f) osc(g) b_c^ceil(n/4) / 2.               (3)

For an infinite stationary line use a finite marginal segment
of the retained chain containing both test sites and these
centers, with a buffer of at least three sites on each end. Their witness regions,
conditional rows and static assumptions are interior; no
hypothesis is imposed on the finite segment's endpoint rows.
For a ring with period p>=2n (and p large enough for the
separated centers), use the first n vertices along each arc,
paying a factor two. It does not affect the exponential rate.

For a positive self-adjoint stationary transition K,
the correlation for a bounded centered f is
<f,K^(nL) f>. The spectral theorem on this subsequence and
density of bounded functions in L^2 of the stationary law
give the transfer gap above constants at least

    log(5)/(4L).                                       (4)

The same applies to a fixed-system positive transfer matrix
with a simple vacuum through its standard stationary ring
return along compatible periods.
General cylinder readings on the stationary Markov line follow
by conditional expectations at their separated boundary
states and taking multiples of L. In particular there is no
restriction to a finite physical interval in the resulting
chain gap.

## 4. Exact obstacles to direct higher-dimensional decimation

The core and joint-boundary estimates (1)-(2) hold on arbitrary
finite-degree graphs. The special property of the line is
preservation of finite-range dependence after eliminating the
intervals. A connected hidden collar may introduce interactions
between distant retained sites, even with all pins good.

For example, a hidden Ising chain y_1,...,y_n has coupling
J>0 and each visible leaf x_i couples to y_i with K_0>0.
Choose 2 tanh J+tanh K_0<1 (ordinary Dobrushin, all pins good).
Eliminate the hidden spins, then condition on visible leaves
x_2,...,x_(n-1). The conditional two-by-two endpoint weight
matrix is, up to positive factors,

    W=E T D_2 T ... D_(n-1) T E^t,

with E_{a,b}=exp(K_0 a b), T_{a,b}=exp(J a b) and
D_i diagonal exp(K_0 x_i b), a,b in {-1,1}.
The matrices E,T have strictly positive determinants, D_i
determinant one. Hence det W>0, proving retained endpoints
remain conditionally dependent at arbitrary separation. The
original graph has degree at most three. A local replica
core swap that redraws the connected collar changes unordered
pair data there; the original sign expansion cannot simply
be inherited by the effective core law.

For an actual temporal geometry, take A independent stationary
symmetric binary columns with positive persistence rho in
(0,1). The original one-site sum 2rho/(1+rho^2)<1 and z=0.
On retaining every Lth FULL spatial slice, compare rows with
both adjacent retained slices all-plus versus all-minus.
They are A-fold Bernoulli products whose scalar parameters
differ by 2rho^L/(1+rho^(2L))>0. Their TV distance tends to
one as A tends to infinity at fixed L, since their empirical
means concentrate at different values. Thus even a simple
gapped product theory fails a volume-uniform small raw
whole-slice diameter based on this decimation.

More generally sparse retained single sites of separation
at least three in the nearest-neighbor Z^d graph for d>=2
have connected eliminated complement: a path entering a
retained site can detour around it by a transverse square
within distance two of that site, containing no other
retained site. A separator skeleton can disconnect hidden
regions, but it also has nearby retained sites for which
(1) gives no small-distance attenuation. These are exact
obstacles to the proposed direct coarse reduction, not
counterexamples to the general static-domination question.

## Scope

Paper proof independently checked by separate Codex reasoning.
No numerical test or hosted review of this dependent note yet.
The general higher-dimensional Question S at arbitrary
theta<1, modulo-gauge block comparisons, actual Wilson
hypotheses, and physical scaling remain open.


## 5. Conditional layered-lattice scaling criterion

Let a fixed spatial torus have M original variables anchored in each
integer time slice, and suppose the local interaction has temporal
range at most one. For a Wilson link field use all anchored variables,
including outgoing temporal links, for the coarse-row comparison.
Later transfer tests may depend only on the spatial slice links.
Assume the same outgoing theta<1 and simultaneous static z bounds
uniformly through arbitrarily large compatible temporal periods at
this fixed spatial torus and cutoff.

Decimation of every Lth retained slice now treats a FULL slice as
one supervariable. The conditional interior has (2L-1) M original
variables, the exterior neighboring set at most 2M, and the
central slice distance at least L. The argument of Sections 1-3
therefore gives

    delta_c <= (2M theta^L+2eta)/(1-theta),
    z_c <= sqrt((2L-1)M z/eta).                         (5)

The retained law remains a strictly positive nearest-neighbor
chain of slice supervariables. For example the bounds

    2M theta^L/(1-theta) <= .005,
    eta <= .01(1-theta)/4,
    z <= eta * 10^-4/[(2L-1)M]                         (6)

suffice for delta_c,z_c<=.01, hence

    m_lat >= log(5)/(4L).                               (7)

Take compatible original periods of the form 2Lk with k growing.
For each fixed spatial torus take the standard positive-transfer
thermal return with its simple vacuum. Correlation tests supported
on spatial slice links are included among the coarse readings;
multiplication by the vacuum gives the usual dense slice test
sector. The subsequence nL in the spectral argument suffices.

For an issued cutoff family with lattice spacing a, if (6) holds
and one can take aL bounded above by C uniformly along the family,
then its physical transfer gaps are bounded below by log(5)/(4C).
A corresponding continuum exclusion requires the convergence of
physical correlations or transfers into the constructed vacuum
sector. To claim uniformity across spatial volumes, all these
inputs and aL must be uniform over the specified volumes. The
M-dependence in (6) is substantial; the independent-column
control in Section 4 demonstrates that a fixed-L raw whole-slice
row diameter is generally unavailable as M grows. No Wilson
input to (6) has been established. This is a conditional
scale criterion, not a volume-uniform statement at fixed cutoff.

## Literature context

The linear mismatch comparison in Section 1 is of the classical
Dobrushin type. For a general comparison framework including
block influences see Patrick Rebeschini and Ramon van Handel,
[Comparison Theorems for Gibbs Measures](https://arxiv.org/abs/1308.4117),
J. Stat. Phys. 157 (2014), 234–281. The purpose of the present
conditional-count argument is to combine a comparison restricted
to good rows with the assumed simultaneous static domination
and the chain-specific decimation. The related replica connection
antecedent is Gandolfi's 2018 paper cited in GLUE5d 9285fd166.
No research priority assertion is made.

