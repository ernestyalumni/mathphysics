# YM-N38i. Signed polynomial certificate for the full-spin isotropic corner

## Result

A stronger sufficient test for the unresolved N38h global row
comparison at temporal and spatial coupling 11949/5000 is the
nonnegativity of one signed polynomial of degree at most four in
the coordinates of each independent chord quaternion. Its constant
term and the same mean dependence appear before taking a row
supremum. Six-dimensional rational charts cover the full simultaneous
conjugacy quotient, including central and collinear configurations.
A certified directed interval cover on these charts could give the
N38g all-pin stride-one inequality at q=1/2 for this fixed open
three-face spatial corner, with all spin labels retained through the
registered tail charge. No cover has been acquired at registration.

## Labels

- **Derived**, conditional on the N38g and N38h finite analytic
  premises: polynomial sufficient test and chart coverage.
- **Design**, no empirical sign: the directed cover and its independent
  check. N38h's original global bound at this isotropic point is
  unresolved. Its 11 local fixture passes do not certify the supremum.
- The existing N36b positive polynomial reciprocal comparison is a
  distinct problem and pays a separate approximation cost.

## Evidence

Dependencies from master at the branch point: N38g, N38h, N38d, N38e
and N39d, in the corresponding notes and evidence directories. Use
the actual exponential magnetic Gram from N39d, Bessel ratios at
the true temporal coupling, and the N38h squared-spin tail.

Write m_i = E_lambda F_i, G_ij = E_lambda F_i F_j and
Sigma = G - m m^T for the 47 primitive real features, with F_0 = 1.
The cap-two electric coefficients are c_i = C_i/N_i in N38g's
notation. Set f_i(x) = F_i(x) and

    u(x) = sum_i c_i m_i f_i(x),
    V(x) = sum_{i,j>=1} c_i c_j Sigma_ij f_i(x) f_j(x).

These are the exact truncated mean and centered variance. All moments
and coefficients are enclosed by directed intervals. Let d=7116/10^6.
The existing N38h isotropic upper for the full row tail is

    8601836976538295512791/1208925819614629174706176 < d.

In particular, both the full mean error and the standard-deviation
error are bounded by d. The N38d positive full-kernel floor is
307147677/10^9 > 5d. Consequently u(x)-4d>0 for every x:
u >= floor - d. Define

    P(x) = (u(x)-4d)^2 - 8 V(x).                       (1)

If P >= 0, then sqrt(8) sqrt(V) <= u-4d. Since sqrt(8)<3,

    sqrt(8) std_lambda(D(x,.))
        <= sqrt(8) (sqrt(V)+d)
        <= u-4d+sqrt(8)d <= u-d
        <= E_lambda D(x,.).

Squaring this inequality gives the desired e <= 1/8 in N38g.
Using four rather than 1+sqrt(8) in (1) adds a small safety margin.
This argument includes every omitted spin by N38h's prior uniform
tail. It requires no separate positive lower on the truncated
variance and no simultaneous lower estimate for each local row.

### The polynomial and domain

The physical cap-two feature F_i is homogeneous of degree n_{rim}
in each corresponding chord's four quaternion coordinates, where
each twice-spin label n_{rim} is at most two. Thus (1) has degree
at most four in each of the three chord groups. Its directed
coefficient expansion preserves all signs before taking bounds.
The constant-direction identities c_0=m_0=1 and Sigma_{0j}=0 hold
exactly.

The tree-gauged spin-network features are invariant under simultaneous
quaternion conjugation. Conjugation rotates the three imaginary
vectors by a common proper rotation. Rotate the first imaginary
vector to the nonnegative first axis, then rotate about that axis
to place the second in the first two axes with nonnegative second
coordinate. If the first vector vanishes, choose any allowed first
axis and use the freedom to place the second in such a plane. If
the second is collinear with the first, its second coordinate is
zero. Hence every triple is represented by

    q1=(a,b,0,0),          b>=0,
    q2=(c,d2,e2,0),        e2>=0,
    q3=(f,g,h,k),

on unit S^1, S^2 and S^3 respectively. No uniqueness of the chart
representative is needed. Both proper rotations and quaternion
conjugation realize this construction, because the SU(2) adjoint
map onto SO(3) is surjective.

For each sphere S^j use the two rational charts

    q0 = sign (1-|z|^2)/(1+|z|^2), qvec = 2z/(1+|z|^2),

with |z|<=1, sign=+1 or -1. Both charts are continuous on the
closed ball, including the equator and poles; their union is S^j.
For the first take z in [0,1], for the second in [-1,1] x [0,1]
intersected with its ball, for the third in [-1,1]^3 intersected
with its ball. These eight rectangular product chart domains
cover the quotient. Reject a box only when one entire group
has lower squared norm > 1. Boxes that meet the sphere-ball
boundary remain in the cover. All chart denominators are >= 1.
Interval coordinate enclosures may be intersected with [-1,1],
because the rational map has unit norm for every real z.

For additional exact cancellations, within each chord group,
replace even powers of the last retained coordinate by powers
of 1 minus the sum of the squares of its other coordinates.
An odd power keeps one factor of the last coordinate. This yields
another representation of (1), valid on these unit spheres.
Taking the maximum of the raw and sphere-reduced interval lower
bounds preserves rigor.

The registered cover will isolate polynomial coefficients once,
then use directed interval operations on dyadic rational boxes.
A box whose certified lower bound is nonnegative is a valid
leaf. For a partial or complete cover, the complete partition
and dispositions are recorded; a missing subtree, unprocessed
box or budget stop leaves the global test unresolved. A complete
cover proves (1) on the compact domain, hence the N38g threshold.
A negative value of (1), or a failed upper test, would exclude
this stronger polynomial sufficient criterion at most.

## Not done / not checked

No physical sign at the isotropic point, no new row fixtures,
no interval acquisition and no cross-family proof review. The
global conclusion requires numerical coefficient and cover
certification independently verified, in addition to the
underlying finite N38g/N38h premises. Even a complete positive
certificate says nothing about the running continuum coupling
or gluing independently projected corners.

## Resume here

Run the registered cover only after the primary source and an
independent model-family certificate checker/reducer are frozen.
Use one monitored niced CPU and keep partial output if the
specified node or time cap stops the traversal. If unresolved,
inspect the genuine unresolved boxes as guidance for a later
preregistered algorithm, or seek a stronger common covariance
upper bound.

### Two possible stronger, separate follow-ups

These are paper designs only and are outside the frozen primary cover.

**Joint mean-variance box certificate.** The preceding N38h
bound pays the largest variance and smallest row mean separately,
even when they cannot occur together. For each nonconstant feature
take an upper amplitude a_i >= sup_x |c_i F_i(x)| from N38h's
spin-network bound. Write v_i(x)=a_i z_i(x) with |z_i|<=1, and
omit coordinates whose amplitude is zero. Then (1) has the form

    P(z) = (u0 + nu·z)^2 - 8 z^T B z,
    u0=1-4d,  nu_i=a_i m_i,  B_ij=a_i a_j Sigma_ij.

For any choice of nonnegative coefficients lambda_i, the sufficient
condition

    [ u0² - sum lambda_i    u0 nu^T                  ]
    [ u0 nu                nu nu^T - 8B + diag(lambda) ] >= 0

is immediate from its quadratic form on (1,z).
Indeed that form is P(z)-sum lambda_i (1-z_i²), so the stated
matrix positivity implies P>=0 on the full independent feature
box. The matrix is affine in the lambda_i. A candidate from
an SDP solver is just a proposal: rational directed bounds for
u0, nu and B and exact interval LDL or a rational PSD witness
are required. Failure of this sufficient test may merely reflect
an unrealizable feature tuple or the restrictions of the diagonal
certificate. In particular it does not establish a bad physical
row. This gives a distinct possible global bound without any pin
search. A cruder grouping alternative uses Minkowski for the
Sigma norm, then the convex maximum of
sqrt(8)||v_G||_{Sigma_GG}-sum_{i in G}m_i v_i over the corners
of each small group box. Summing those maxima and comparing with
u0 yields another sufficient test, with no assumptions on the
sign of cross-group covariances. Keep these designs separate from
the preregistered interval run.

**Rational chart polynomial in Bernstein form.** For any of the
eight sign charts, let r_g=1+|z_g|². Multiply P(q(z)) by
prod_g r_g^4. This multiplier is strictly positive everywhere
on the chart rectangle, including outside the product of unit
balls. Each chord's polynomial numerator then has total degree
at most eight in its parameter group, because each coordinate
numerator and each unused denominator factor have degree at
most two. The exact resulting six-variable polynomial has
a valid rectangular degree bound eight in every variable.
There are at most 9^6 tensor-product Bernstein coefficients
per chart under that bound. A box with all coefficients
nonnegative is a sufficient positive box since the Bernstein
basis is positive and sums to one. Convert from the power basis
by the rational triangular identity

    t^k = sum_{j=k}^n [binom(j,k)/binom(n,k)] B_j^n(t),
    B_j^n(t)=binom(n,j)t^j(1-t)^(n-j),

on each coordinate rescaled affinely to [0,1]. Repeated midpoint
subdivision is the de Casteljau convex combination with weights
1/2, directed exactly. It preserves coefficient intervals and tends
to the value of the polynomial on shrinking boxes; a strict
uniformly positive polynomial on a compact domain is therefore
certified after finite subdivision given sufficiently narrow
coefficient interval bounds. Replace a coefficient interval by
its lower bound only after this transform. This respects the
actual rational chart dependency rather than interval-enclosing
each quaternion coordinate independently. For a future GPU
implementation, each depth-step is a batched positive tensor
contraction, with the directed arithmetic and exact coefficient
scale specified and registered before any runs. The coefficient
array may be tiled by chart and variable, without constructing a
full transfer matrix.

**Invariant-polynomial cover.** A promising alternative compresses
the signed polynomial before bounding it. Write q_i=(a_i,w_i)
with w_i in R³. Simultaneous conjugation preserves a_i,
g_ij=w_i·w_j (i<=j), and T=det(w_1,w_2,w_3). To produce a
certified coefficient conversion, for a feature of chord degrees
(n_1,n_2,n_3), enumerate invariant monomials with those weighted
degrees: a_i contributes one to degree i, g_ij contributes one
to each of i,j (two if i=j), and T contributes one to each.
Expand these candidates in the twelve Cartesian quaternion
variables, solve an exact rational linear system, and verify
the entire resulting Cartesian coefficient dictionary against
the frozen F_i. A failure to match leaves the conversion
unresolved. This certificate requires no assumption about the
completeness of the enumerated invariant monomials. T²=det(g)
allows higher even powers to be replaced, and g_ii=1-a_i²
holds on the chord spheres. Expand (1) with these substitutions
before taking interval bounds.

There is a useful compact six-variable parametrization of these
invariants. Let r_i=sqrt(1-a_i²), take u_12,u_13,u_23 in [-1,1],
and define

    J = 1 + 2 u_12 u_13 u_23 - u_12² - u_13² - u_23².
    g_ij = r_i r_j u_ij (i≠j),   g_ii = r_i²,
    T = sign r_1 r_2 r_3 sqrt(J), sign in {+1,-1}.

The domain is a_i in [-1,1], u_ij in [-1,1], J>=0.
Each real physical triple admits this representation. If some
r_i vanish, extend the nonzero normalized imaginary vectors by
any unit vectors; the resulting normalized Gram is still
positive semidefinite. Conversely the real symmetric three
by three matrix with diagonal one and off-diagonal u_ij is
positive semidefinite by the one-, two- and three-index principal
minors. It is a Gram matrix of three unit vectors in R³; a
reflection changes the determinant sign without changing dots.
Then the above invariants arise from a physical triple. At J=0
the sign is immaterial. The formula requires no division by
r_i or sqrt(J), including at their zero sets.

A monomial in a_i, g_ij (i<j) and T takes the form

    (prod_i a_i^p_i r_i^q_i) (prod_{i<j} u_ij^b_ij)
           sign^k J^(k/2),

where q_i=sum_{j≠i} b_ij+k. The univariate factor
a^p (1-a²)^(q/2) admits an exact directed range on any interval:
use endpoints, zero if included, and the stationary points
a=±sqrt(p/(p+q)) for p,q>0, obtained by differentiating its
absolute square. Square-root endpoints and integer powers are
enclosed outward. The p=0, q=0 and constant cases are monotone
on each sign interval. This preserves the quaternion sphere
dependence directly instead of paying independent ranges for
a and r. Hadamard gives 0<=J<=1 on the physical domain. A
six-variable box with upper J<0 is exterior, while a box with
J lower negative and upper nonnegative retains the physical
part, clipping the evaluated J range to [0,1].

An invariant-coefficient proof followed by this box cover has
the same threshold and spin-tail budget, but may yield many
fewer signed terms than Cartesian interval arithmetic. No
invariant dictionaries, sign, or cover data are acquired here.
This is a separate future registration.

## Primary acquisition, after the preregistration

The design at 8b337baec and primary source at 46f7f1a87 preceded
the only primary run. Another model-family verifier was frozen on
its separate branch before acquisition, with its schema changes
recorded by the coordinator. No primary source, polynomial threshold,
fixture, chart or numerical tolerance changed. The command was

    timeout 240 nice -n 19 python3 -B cover.py GRAM_CSV N38E_DIRECTORY COVER_JSON

with a 512 MiB process address-space cap and one monitored desktop
CPU. No GPU was used. The program reached the registered time cap,
returned 124, and its last atomic checkpoint is archived as
`ledger/evidence/YM-N38i/cover-primary.json` with log alongside.
Its SHA-256 is
`401ef88589fd60b606fb1a1070505977b69ea243f9cdc470234ad83835047408`.

The exact directed Cartesian signed polynomial has 7956 terms;
the sphere-reduced representation has 3132. The saved checkpoint
records the following counts.

| Processed nodes | Pass leaves | Exterior leaves | Depth stops | Pending subtrees |
|---:|---:|---:|---:|---:|
| 3750 | 891 | 0 | 0 | 1976 |

The minimum recorded pass lower endpoint is the positive dyadic
270600197495264555726 / 2^80. The checkpoint partitions all eight
charts into the terminal leaves and pending subtrees according to
the primary algorithm. The independent verifier must check that
partition and each pass. The outcome is **UNRESOLVED** because 1976
subtrees remain pending. The periodic checkpoint may precede the
final attempted node, so the reported counts are those of the
durable checkpoint only. No cap extension, resumed traversal or
second grid was performed. All hardware was released.

This partial certificate cannot establish the isotropic one-stride
sign, regardless of the number of pass leaves. The signed polynomial
form and the invariant-coordinate follow-up provide a more precise
route to the missing uniform bound.

## Independent arithmetic and partition check

The independent model-family replay on ARM64 verified all 891
listed pass leaves. Its separate directed polynomial expansion,
sphere reduction and leaf evaluation found strictly positive
lower enclosures on all these leaves, with minimum
50202986405228407654450 / 2^80. The prefix-trie check confirms
that the 891 accepted leaves and 1976 pending subtrees form
complete, nonoverlapping partitions of the eight charts. The
exact term counts 7956 and 3132 agree as well. Source freeze,
interface corrections before acquisition, input digests and
receipt are in the separate YM-N38ir evidence (gather alongside
this packet). The replay result is partial, as it must be:
the 1976 pending subtrees remain without a positivity proof.
No isotropic whole-corner sign follows.
