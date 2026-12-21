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
