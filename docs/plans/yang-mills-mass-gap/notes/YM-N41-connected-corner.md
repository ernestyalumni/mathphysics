# YM-N41. Connected shared-edge Wilson comparison and the two-corner tensor design

## Result

On the ordinary SU(2) graph of two square faces sharing one edge,
at beta_t=beta_s=11949/5000, the full-spin row test of N38g
gives e<.1162 and the one-elementary-step N35 comparison
at q=21/50=.42 for every early pin and terminal time 2<=t<=P-1.
The graph has the six-link rectangle mode from N40, with its
common edge and site projections included. The proof uses
positive Bessel series and Haar spin-network orthogonality.
For two full three-face corners sharing that edge, a complete
fusion basis, a factorial tail, and an actual-return Gram contraction
are specified. The full two-corner sign remains open.

## Labels

- **Conjectured**, a new natural-language all-spin finite-geometry
  proof accepted in an independent Codex-family paper review
  (03817c2a5), with the precision clarification in
  section 2. Cross-family paper review remains outstanding.
  The local Qwen-assisted independent exact scalar check
  passed all 58 comparisons; the primary exception is
  recorded below.
- **Derived algebra and design**, unexecuted full two-corner
  contraction. Independent source freeze is required before
  numerical validation or measurement.
- No statement about spatial-volume-uniform estimates on the
  isotropic lattice or physical continuum mass gaps is inferred.

## Evidence

R72, section on the coupled two-square model, and R80a, section
on physical transfer, establish the theta graph's complete spin
basis. N38g derives a true-return row test on three faces.
N38b derives the one-link factorial ceiling and a spanning-tree
feature bound. N40 section 1 identifies the shared-edge loop
obstruction. N35C section 3 defines the conditional operators.
All these source notes were opened in mathphysics@087cfdb1a.
The present contribution combines the existing exact electric
basis with a new direct bound for the full ordinary return at the
isotropic coupling. The two-square geometry is an earlier
benchmark (R72/R80a); the claim here concerns its all-pin
conditional comparison.

### 1. Exact two-face representation and actual return

Let A and B be the two oriented length-three detours between
the endpoints of the shared link, oriented the same way and
closed against that link. Gauge-fix a spanning tree containing
the common link. The two loop holonomies A,B are independent
Haar variables on a single slice prior to the magnetic weight.
The remaining gauge action is *one* simultaneous conjugation
on A,B. The single-slice reference probability in the ordinary
Wilson ring is

    lambda(dA,dB) = exp(s tau(A)+s tau(B))/z(s)^2 dA dB,
    z(s) = integral exp(s tau(U)) dU.

It contains both magnetic half-weights, one from each incident
temporal transfer. It is a product on the chord coordinates
but the full electric kernel is not a product. The seven-link
electric kernel is projected over all site gauges. At each
degree-two vertex the two adjacent path spins must coincide.
The three reduced path lengths are 3,1,3. Write a,b,J for
twice-spins on the two detours and the shared link, d_n=n+1
for dimensions, and alpha_n=c_n(beta_t)=I_(n+1)(beta_t)/I_1(beta_t).
The admissible labels are

    a,b>=0, J=|a-b|,|a-b|+2,...,a+b.

At both trivalent endpoints the invariant has multiplicity
one for these labels. In the common-link tree gauge the R72
Wigner-matrix representative is

    phi_(a,J,b)(A,B) = sqrt(d_a d_b/d_J)
                      Tr[P_J(D^a(A) tensor D^b(B))],

where P_J is the orthogonal projector onto spin J/2 in
V_a tensor V_b. The projector is shared by the two detours.
By Schur orthogonality the squared Haar norm of the unscaled
trace is Tr(P_J^2)/(d_a d_b)=d_J/(d_a d_b).
For different a,b use orthogonality of inequivalent
irreducible matrix coefficients, and for different J use
P_J P_J'=0. Completeness follows from the decomposition of
V_a tensor V_b, with multiplicity one at both endpoints.
The functions are real, since the antiunitary intertwiners
identifying each SU(2) representation with its conjugate
commute with the matrices and preserve every unique total-spin
subspace. Equivalently the same proof below can use complex
conjugates and L2 norms.

For d_n=n+1 we have, uniformly,

    |phi_(a,J,b)| <= sqrt(d_a d_b d_J),
    E_lambda phi_(a,J,b) = sqrt(d_a d_b d_J) c_a(s)c_b(s).

The first follows by summing the diagonal of a unitary over a
rank-d_J projector. The second follows from centrality and
the Weyl-character expansion, which gives E D^n(A)=c_n(s)I.
The ordinary normalized electric kernel D is the Markov kernel

    D(x,y)=sum_(a,J,b) alpha_a^3 alpha_J alpha_b^3
                         phi_(a,J,b)(x) conjugate(phi_(a,J,b)(y)).

Each power three is the convolution over a length-three
detour. The shared elementary link contributes alpha_J
once. The constant comes from a=b=J=0. The series
converges absolutely uniformly: the preceding supremum
and factorial upper on alpha give a convergent separable
majorant after dropping the triangle restriction. Thus
all manipulations of means and L2 norms below admit the
ordinary sum without a regulator.

For a=b=1,J=0, the projector onto the fundamental singlet
is the antisymmetric two-dimensional-slot pairing. The
identity Tr[P_0(A tensor B)]=Tr(AB^(-1))/2 gives
phi_(1,0,1)=chi_1(AB^(-1)), Haar norm one and electric
coefficient alpha_1^6. This is N40's six-link rectangle.
It is the shared-link-spin-zero mode, which would be lost
if the two nontrivial open detour representations were
separately closed. Integrating its second loop over
conjugation gives chi_1(A)chi_1(B)/2, and the nonzero
residual is detected by the common spin basis. The J=2
channel at a=b=1 has the same two outer spins, with shared
spin one and electric coefficient alpha_1^6 alpha_2.
Both are kept.

At terminal time t, condition on the actual pin at time
zero and the one-step ancestor x. Before integrating the
ordinary return arc, each step is h D h with
h=exp(s(tau(A)+tau(B))/2). Factoring the remaining arc
at its first step gives the terminal row proportional to

    D(x,y) F(y) lambda(dy),       F(y)=integral D(y,z) pi(dz)

for a positive finite measure pi determined by the rest of
that arc. A one-step return ending at the pin corresponds
to a point measure. The same representation holds in the
reverse direction with its own pi. In particular no
endpoint tilt saturating an arbitrary external field is
substituted for the ordinary return. Let

    mu(x)=E_lambda D(x,Y),  sigma(x)^2=Var_lambda D(x,Y),
    e=sup_x sigma(x)^2/mu(x)^2.

This is N38g's sufficient criterion, now on the connected
graph. Write p_x=D(x,.)/mu(x). Normalize F to integral
one under lambda. By symmetry F is a convex mixture of
the p_z. Both F and p_x have distance at most sqrt(e) from
one in L2(lambda). Thus a_x=E_lambda(F p_x) >= 1-e,
and the total variation distance of the normalized row
F p_x lambda/a_x from F lambda is at most

    [sqrt(e(1+e))+e]/[2(1-e)].

The two-row diameter in both directions is at most
v(e)=(sqrt(e(1+e))+e)/(1-e). For the conditional
expectation between the two slices this bounds
oscillation in both directions by v(e). Apply the two
operators consecutively. Their composition K1 is a
positive Markov operator preserving constants with
oscillation contraction v(e)^2. Since the finite compact
group's pinned densities are continuous and strictly
positive, K1 has a continuous bounded kernel and every
nonzero eigenvalue of its restriction to centered
functions has a continuous eigenfunction. Applying the
oscillation inequality to that eigenfunction gives
K1<=v(e)^2 I on the centered subspace. K2 is likewise
positive and fixes constants, including the zero-centered
case when its ancestor is the pin at t=2. Hence

    (1+q) K1-K2 <= q I    if    q>=v(e)^2/(1-v(e)^2).       (1)

The argument applies every allowed pin and time, and uses
the original temporal period.

### 2. Full-spin coefficient bounds from a positive series

All decimals in this proof denote exact terminating
rationals. Put beta=11949/5000, x=beta/2=1.1949,
w=x^2. Then 1.427<w<1.428 and

    S_n = x^n/(n+1)! H_n,
    H_n = sum_(k>=0) w^k (n+1)!/[k!(n+k+1)!],
    alpha_n=S_n/S_0.

This is the same normalized Bessel series as N38b/h.
Term ratios in H_n are w/[(k+1)(n+k+2)], decreasing
as k grows. The first omitted term divided by one minus
its successor ratio gives an upper for the whole omitted
tail. The following useful coarse inequalities can be
obtained with four retained powers (k=0,...,4).

    1.9 < H_0 < 1.907,
    1.567 < H_1 < 1.575,
    H_2 < 1.42, H_3 < 1.33.

For example the first four H_0 terms exceed
1+.7135+.1696+.0201, while H_0 is at most
1+.714+.170+.02023+.001445+.000073 < 1.907
by the geometric remainder at k=5. For H_1 the first
four terms exceed 1+.4756+.0848+.0080. The upper
sums through k=4 and the geometric remainders give
H_1<1+.476+.085+.0081+.000485+.000021,
H_2<1+.357+.051+.00405+.000207+.000009, and
H_3<1+.2856+.034+.00232+.000104+.000004.
Each displayed upper term is at least the corresponding
term or tail with w=1.428. Four first-degree upper terms
are equalities at this endpoint. Since the actual w is
strictly smaller, its first-degree terms satisfy the
strict bounds. The H_0 first-degree lower bound is
likewise an equality at the lower artificial endpoint. In particular
H_3's k>=5 term sum is below .000004 because its k=5
denominator is 120*5*6*7*8*9 and its consecutive ratios
are below .024.

Use .597<x/2<.598, x^2/6<.238 and x^3/24<.0712.
The ratios satisfy

    .49 < alpha_1 < .50,
    alpha_2 < .18, alpha_3 < .05,
    alpha_n <= x^n/(n+1)! < (6/5)^n/(n+1)!  (n>=4).       (2)

Indeed .597*1.567>.49*1.907,
.598*1.575<.50*1.9, .238*1.42<.18*1.9,
and .0712*1.33<.05*1.9.
The factorial inequality follows by replacing the
(n+1)!/(n+k+1)! factor in H_n by 1/(k+1)!,
term by term. Since the coupling is isotropic,
c_n(s)=alpha_n.

Define three nonnegative series

    A2 = sum_(n>=2) d_n^2 alpha_n^4,
    B2 = sum_(n>=2) d_n alpha_n^3,
    G  = sum_(n>=0) d_n alpha_n.

They obey

    A2 < .01, B2 < .019, G < 2.86.                        (3)

To bound A2, the n=2 and n=3 terms are at most
9*.18^4=.00944784 and 16*.05^4=.0001. For the
factorial majorant from n=4 the initial term is below
25*.018^4 and the consecutive ratio at most
(6/5)^2*(1/5)^4=.002304. Its entire tail is less
than .000003. Similarly B2's first two terms are
3*.18^3=.017496 and 4*.05^3=.0005, and the remaining
tail begins below 5*.018^3, ratio at most
(6/5)*(1/5)^3=.0096, hence below .00003.
For G use the n=0,1,2,3 sum at most 1+1+.54+.2,
and the tail from n=4 is bounded by the first term
(6/5)^4/4!=.0864 divided by 1-.24, below .114.
These also give alpha_n<.18 for every n>=2; the
factorial majorant at n=4 is .01728 and decreases.
No numerical quadrature and no rounded empirical
coefficient values enter (2)--(3).

### 3. Row standard deviation and mean

Split D-1 into two axis sums and a genuinely mixed sum.
When b=0 admissibility forces J=a and the normalized
feature is chi_a(A). Likewise when a=0 it is chi_b(B).
For each row the two centered axis sums are orthogonal
in L2(lambda), since the two reference coordinates are
independent. The fundamental character's variance is

    Var_lambda chi_1(A)=1+3 alpha_2-4 alpha_1^2
                       < .77^2,

using chi_1^2=chi_0+chi_2 and (2). The higher character
terms are charged by their supremum norm d_a for both
the pointwise coefficient and the centered L2 norm
(the latter is at most the uncentered L2 norm).
Consequently each axis standard deviation is at most
2*.5^4*.77+A2<.10625. Orthogonality of the two sums
then bounds their combined standard deviation by
sqrt(2)*.10625<.151.

For the mixed terms a=b=1, J=0 or J=2. The J=0
rectangle has variance
1+3 alpha_2^2-4 alpha_1^4 <= 1 under lambda.
Indeed the product AB^(-1) has central convolution
coefficients alpha_n^2. Its standard deviation is at
most one, and its supremum is two. Its contribution
is at most 2*.5^6=.03125. For J=2 the squared
supremum bound is d_1^2 d_2=12. Its standard-deviation
contribution is at most 12*.5^6*.18=.03375. Together
these are at most .065.

For all other a,b>0, drop the triangle restriction in
the sum over J, and charge each feature by its squared
supremum d_a d_b d_J. The contribution is strictly below

    G [2*(2*.5^3)*B2 + B2^2] < .029.

This is a bound on the sum of standard deviations,
using the triangle inequality after centering. No
independence between the mixed modes and axis terms
is assumed. Altogether, uniformly in the complete
configuration x, including relative angles of A,B,

    sigma(x) < .151+.065+.029 = .245.                     (4)

For the mean, on either axis use
|phi(x) E_lambda phi(Y)| <= d_a^2 alpha_a, so the
mean departure of the two axes is at most

    2[4*.5^5+.18*A2] < .2536.

For mixed terms the exact mean formula from section 1
gives the bound d_a d_b d_J alpha_a^4 alpha_b^4 alpha_J
after multiplication by the electric coefficient.
The a=b=1 contribution to the mean departure is at most
(2*.5^4)^2*(1+3*.18)=.0240625<.0241.
For the remaining mixed terms define
C2=sum_(n>=2) d_n alpha_n^4 <= A2/3 < 1/300.
Their contribution is less than

    2.86 [2*(1/8)*(1/300)+(1/300)^2] < .0025.

It follows uniformly that

    mu(x) > 1-.2536-.0241-.0025 = .7198 > .719.            (5)

Equations (4)--(5) give

    e < (245/719)^2 = 60025/516961 < E = 581/5000.

For vstar=27/50,
vstar*(1-E)-E=90263/250000>0 and its square is
8147409169/62500000000, while
E*(1+E)=8106402500/62500000000.
Thus v(e)<=vstar and the threshold in (1) is at most
729/1771<21/50. This proves the claimed q=.42 for
the full untruncated connected two-face graph with
both ordinary temporal frame integrations.

### 4. Extend the physical basis to two full shared-edge corners

Fix the reduced path diagram with six vertices
0,1,2,3,4,5 and edges

    radial (length 1): 01,02,03,04,05
    rim    (length 2): 12,13,23,14,15,45.

The first corner consists of K4 on 0,1,2,3 and the
second of K4 on 0,1,4,5. They share the physical
radial edge 01. This is the graph of two opposite
open corners sharing an edge, with twelve spatial vertices
and seventeen spatial links before suppressing the six
degree-two vertices. After gauge-fixing the radial tree,
the six rim paths give six independent Haar chord variables.
Each of the six face holonomies is its associated chord,
up to orientation. The magnetic one-slice reference
probability is the product of six exp(s tau)/z(s) weights
on those coordinates, with one common residual conjugation.
The electric kernel must retain one common edge and one
gauge at each shared endpoint.

Representations n_e on the eleven reduced paths satisfy
the electric factor

    C(n)=prod_e alpha_(n_e)^(length(e)).

At vertices 2,3,4,5 there is a unique invariant if the
three incident labels obey the SU(2) triangle and parity
conditions, and no invariant otherwise. At vertex 0 fuse
the pair (n_02,n_03) to k_A, the pair (n_04,n_05) to
k_B, then k_A,k_B,n_01 to the singlet. At vertex 1 fuse
(n_12,n_13) to ell_A, (n_14,n_15) to ell_B, then
ell_A,ell_B,n_01 to the singlet. These two separate lists
of fusion choices give orthogonal intertwiner bases
at the two five-valent vertices. Their allowed pair
channels are precisely the corresponding tensor product
intervals with step two, with the final triple admissible.
By Peter--Weyl each distinct choice at the shared endpoints
is a separate physical spin-network function, with
electric eigenvalue C(n).

Let M0(n), M1(n) count the two lists of admissible
channel pairs. At cap n_e<=K on actual link twice-spins
the rank is

    R(K)=sum_(n in {0,...,K}^11) M0(n) M1(n)
                    product_(v=2,3,4,5) indicator(trivalent v).

Intermediate fused channels can be as large as 2K.
For example at K=1 take n_01=n_23=n_45=0 and all
other n_e=1. At vertex 0 the two pairs fuse either
both to zero or both to two; independently the same
holds at vertex 1. At each of 2,3,4,5 the triple
(1,1,0) is admissible. This single physical labeling
has multiplicity four. Limiting all intermediate
fused channels to K would incorrectly leave multiplicity
one. This example also provides an exact integer control
for a state-enumeration implementation. Independent
corner projections would erase the relative frames.

### 5. Full-spin tail and a magnetic tensor contraction

For each label and each intertwiner choose the normalized
spin-network basis phi_s with probability Haar reference.
There is an all-spin bound

    |phi_s(x)| <= prod_(e not in T) d_(n_e)                 (6)

for any spanning tree T of the reduced graph. To prove it,
contract two unit invariant tensors across a tree edge
with matching dual irreducible legs. The reduced density
on that leg from either normalized tensor is I/d by
Schur's lemma, so the squared norm after contraction is
1/d. Renormalizing yields a unit invariant tensor on all
remaining legs. Iterate to one tensor with the two
exposed legs of each chord. Cauchy--Schwarz for that
tensor against the tensor product of chord unitary
matrices gives a factor product sqrt(d) for chords.
Including the original Peter--Weyl normalization factor
product sqrt(d) over all edges proves (6).
This argument applies at high-valence invariant tensors
and retains their multiplicities.

Let D_K keep every network with physical path spins
n_e<=K and all allowed intertwiner labels. Haar
orthogonality in the second coordinate, followed by the
density comparison to the magnetic law, gives

    sup_x ||D(x,.)-D_K(x,.)||_lambda^2 <= W(s)
         sum_(max n_e>K) M(n) C(n)^2
                min_T prod_(e not in T) d_(n_e)^2,       (7)
    W(s)=exp(6|s|)/z(s)^6.

Here M(n)=M0(n)M1(n) times the four trivalence indicators.
For a finite tail enumeration use the actual M(n) and
minimum tree bound. To bound the remaining infinite tail
one can drop all vertex restrictions, use
M(n)<=prod_e d_(n_e)^2 (the dimension bound on the
tensor product at each vertex), and bound the squared
feature norm by prod_e d_(n_e)^2. This gives a separable
upper using eleven weights d_n^4 alpha_n^(2 length(e)).
For max n_e>N, union bound by a sum over the marked
edge with n>N, times the full sums on all others.
The ratio of consecutive factorial majorant terms is

    ((n+2)/(n+1))^4 (|beta_t|/(2(n+2)))^(2 length(e)),

monotonically decreasing in n. Use the first omitted
term divided by one minus the successor ratio when
that ratio is strictly below one. The resulting tail
is valid for all coupling, and decreases to zero at
fixed coupling as K tends to infinity. The mean and
standard deviation each incur at most the square root
of (7). It is permissible to tighten the multiplicity
or spanning-tree estimates, but not to omit interface
channels.

For the truncated exact magnetic Gram, do not expand
six independent chord monomial grids. Let V_n be the
spin n/2 space and D^n its representation. For chord
twice-spins n,m in a pair of features define

    W_nm(s) = integral D^n(U) tensor conjugate(D^m(U))
                         exp(s tau(U))/z(s) dU
            = sum_(r=|n-m| step 2}^{n+m} c_r(s) P_r^(n,m).

The identity follows by the multiplicity-one
decomposition of V_n tensor conjugate(V_m), with
normalized central integral c_r(s) on each summand.
Thus the Gram of two spin-network functions is a
contraction of their paired vertex tensors, identity
radial propagators in the fixed tree gauge, and six
exact chord matrices W_nm(s). Its entries are signed
coefficients linear in products of the six Bessel
ratios. With unnormalized symmetric-power bases of
binary spinors the SU(2) projectors and intertwiners
can be represented over the rationals using the
invariant alternating tensor and binomial factors.
Equivalently, obtain each projector as the Lagrange
polynomial of total-spin Casimir at the distinct
eigenvalues r(r+2). Keep the rational norm multipliers
explicit, as in N38e. For bounded K a modular CUDA
C++ contraction can produce exact rational coefficient
tables by CRT, keeping sign information. The mean
vector is the constant-feature Gram row. Haar
orthogonality at s=0, the two-face subgraph controls
(kill all unused link spins), and the spin-one mixed
rectangle coefficients test both normalization and
interface retention. The registration in
`ledger/evidence/YM-N41/registration.md` specifies the
initial bounded validation stages.

To apply the actual-return estimate of section 1, set
u_K(x)=sum_s C_s phi_s(x) m_s,
V_K(x)=sum_(s,t) C_s C_t phi_s(x) phi_t(x)
                         (G_st-m_s m_t)
in a normalized real basis, where G is the above
Gram. The fixed path-spin spaces are invariant under
complex conjugation, so a real orthonormal basis can be
chosen within each electric eigenspace. If a complex
basis is used, insert the corresponding conjugates in
these two expressions. With tail upper d_K from (7), a sufficient global
test at e<=1/8 is

    (u_K-4d_K)^2-8 V_K > 0,    4d_K<1.                  (8)

As in the N38ja audit, positivity everywhere and Haar
mean 1-4d_K fix the sign u_K-4d_K>0 on the connected
configuration space SU(2)^6. Then
mu-sqrt(8) sigma > (3-sqrt(8))d_K, where mu and sigma
refer to the full kernel. One may instead certify a
direct bound as in sections 2--3. These are valid
criteria on this complete graph. A six-chord global
sign interval cover has not been built. The tensor
contraction computes exact Gram data and does not itself
establish (8).

### 6. A smaller actual-return reduction: contract through the shared frame

The separate corner magnetic laws are products on the six
chords, but the shared temporal frames must be common in the
ordinary electric kernel. This gives a way to compute its first
two row moments without enumerating the full six-chord Gram.

Use the tree gauge of section 4. Write k for the normalized
one-link temporal Wilson density and p=k*k for its two-step
convolution. Choose the orientation of each rim chord so that
its outer path variable is the inverse chord. The electric
kernel in this gauge is the normalized frame integral

    D(x,y) = integral prod_(i=1,...,5) k(g_0 g_i^(-1))
          prod_(rim ij) p(x_ij g_i y_ij^(-1) g_j^(-1))
          prod_(v=0,...,5) dg_v.                         (9)

Indeed each radial path has length one, while integrating
the bivalent gauge on a rim path of length two yields p.
The product Haar measures of the radial tree and all frame
variables preserve the normalization. Fix g_1=r, and change
variables to g_i=hat_g_i r with hat_g_1=I. In the radial
tree law, hat_g_0 is one k-distributed frame g, and
hat_g_i=n_i g for i=2,3,4,5 with four independent k-distributed
frames n_i. This follows by translating Haar at each vertex
and centrality and inversion symmetry of k. The only common
variable in the two corners after fixing r is g.

Define the open-frame kernel in corner A by

    H_A(g;x_A,y_A) =
      E_(n_2,n_3) prod_(ij=12,13,23)
           p(x_ij hat_g_i y_ij^(-1) hat_g_j^(-1)),

and similarly H_B from n_4,n_5 and rims 14,15,45. These
conditional positive kernels are each normalized in y
against product Haar, since for any fixed frames the three
rim arguments are affine left-right group translations of the
three independent y variables. Then (9) becomes exactly

    D_open(x,y) = E_(g~k) H_A(g;x_A,y_A) H_B(g;x_B,y_B),
    D(x,y)      = integral D_open(x,r y r^(-1)) dr.       (10)

The last simultaneous conjugation acts on all six chords,
once. The open density is only a representation used to
evaluate the projected kernel; it is not a replacement
physical transfer. The actual mean under the product
magnetic reference lambda is unchanged by the last
averaging, and its variance is no larger than that of
D_open by Jensen's inequality, since lambda is invariant
under simultaneous conjugation.

For each corner C introduce its conditional mean and
two-replica uncentered inner product

    m_C(g) = E_(lambda_C) H_C(g;x_C,Y_C),
    T_C(g,g') = E_(lambda_C) H_C(g;x_C,Y_C)
                              H_C(g';x_C,Y_C).

The exact mean and an upper on the exact second moment
of the full projected kernel are

    mu(x) = E_g m_A(g)m_B(g),
    E_lambda D(x,Y)^2 <= E_(g,g') T_A(g,g') T_B(g,g'),   (11)

where g,g' are independent k-distributed shared frames.
The products are before integration of that shared frame.
If a sharper direct second moment is needed, include
one additional independent Haar rotation r in the second
factor inside both T_C integrals, replacing its second
argument Y_C by rY_C r^(-1). The same r must be used in
both corners. Integrating r makes the second line an
equality, by the Haar change of variables reducing the
two root-frame averages to one relative rotation.
Equations (10)--(11) hold at every row, including the
relative rotation of x_A and x_B. They do not follow
by multiplying isolated, independently projected
corner kernels.

For an alternative sufficient condition, write the positive
normalized H_C(g;x_C,.)/m_C(g)=p_C(g,.) and suppose
their squared L2 distances from one under lambda_C are
uniformly bounded by b for all x_C,g. Equation (10), after
division by its mean, is a convex mixture of p_A(g) p_B(g)
on the product space, with probability proportional to
k(g)m_A(g)m_B(g)dg. By orthogonality for product
probabilities, Jensen gives e <= (1+b)^2-1, so b<=sqrt(9/8)-1
is sufficient for the original N38g e<=1/8 target. The
numerical open-frame ratios of the N38ja Opus audit average
over g before squaring. They do not give this stronger
uniform conditional b. The exact two-replica formula (11)
avoids requiring that uniform b.

### 6a. A sufficient single-corner interface test

The full two-corner sign can also be reduced to two uniform
quantities for one open corner, maintaining the shared-frame
correlation as a controlled error. For C=A or B let

    Hbar_C = E_g H_C(g), mbar_C = E_lambda Hbar_C,
    pbar_C = Hbar_C/mbar_C,
    f_C(g) = (H_C(g)-Hbar_C)/mbar_C,

where the row x_C is fixed and each function is in
L2(lambda_C). Then E_lambda pbar_C=1, and E_g f_C(g)=0
as a vector in that Hilbert space. Define

    e0_C = ||pbar_C-1||^2,
    t_C  = E_g ||f_C(g)||^2.

The former is the open-frame row ratio averaged over the
shared radial frame. The latter measures the residual
dependence on that actual common frame. From (10),

    D_open/(mbar_A mbar_B)
         = pbar_A tensor pbar_B + R,
    R = E_g f_A(g) tensor f_B(g).

Thus ||R|| <= sqrt(t_A t_B) by Minkowski and Cauchy--Schwarz
over the common frame. The same upper bounds its mean
and the norm after centering. The product of the two
normalized marginal functions has centered squared norm
(1+e0_A)(1+e0_B)-1 under the product magnetic measure.
The subsequent common conjugation in (10) preserves the
mean and contracts the centered L2 norm. Consequently,
if T=sqrt(t_A t_B)<1, the actual full row coefficient
is bounded by

    e <= [ (sqrt((1+e0_A)(1+e0_B)-1)+T)/(1-T) ]^2.       (14)

In particular the two simultaneous **uniform** bounds

    e0_C <= 1/25,  t_C <= 1/25

suffice for e<1/8. Indeed the product's centered norm
is sqrt(51/625)<2/7, since 51*49<4*625. The quotient
in (14) is then less than ((2/7)+(1/25))/(24/25)=19/56,
whose square 361/3136 is less than 1/8.
Equation (14) controls the genuinely connected graph,
including the missing rectangle and relative rotation.
Its separate t premise is false at the isotropic coupling
(see section 6d). The open-frame
samples in the N38ja Opus audit suggest that the e0_C
target may be reasonable, but a sampled lower bound on a
supremum supplies no uniform upper on e0_C or on t_C.

The interface quantity has a convenient exact variance
identity,

    t_C = [E_g T_C(g,g)-E_(g,g') T_C(g,g')]/mbar_C^2.

Both terms use the three-rim corner contraction. They
differ only in whether the same shared frame or two
independent shared frames are used. Keeping their signed
difference before interval evaluation is important. If
the separate t_C test proves too costly, the full
cross-corner residual satisfies the exact norm identity

    ||R||^2 =
       E_(g,g') <f_A(g),f_A(g')> <f_B(g),f_B(g')>,

so the actual shared-frame coupling can be bounded
without the Cauchy--Schwarz product in (14). Neither
criterion involves the unknown infinite-volume spectrum.

### 6b. Electric-only obstruction to the interface variance target

There is a simple exact control against the separate t_C
certificate in section 6a. Keep the temporal coupling
beta_t=11949/5000, but take s=0, so the single-chord
reference is Haar and mbar_C=1. For each of the two
rims 12 and 13 meeting the endpoint with fixed frame,
integrate H_A(g;x,Y) over the other two Y coordinates.
The corresponding p factors become one. Then integrate
the nonshared radial frame n_i against k. The remaining
single-rim function is

    sum_(n>=0) d_n alpha_n^3 chi_n(x_1i Y_1i^(-1) g^(-1)).

This follows directly by the character expansion of p
and the Fourier coefficient alpha_n of k. Averaging in
g multiplies the nth coefficient by alpha_n. The component
of H_A(g)-Hbar_A depending only on that rim is its
conditional Haar projection, and is centered. Project
further onto its fundamental spin subspace. The two
resulting single-rim functions are orthogonal because
different chord variables are independent Haar and both
functions have Haar mean zero. The normalized Haar
squared norm of a translated fundamental character is
one. Since its g-average is alpha_1 times the unshifted
function, the mean squared norm of the translated
character minus its g-average is 1-alpha_1^2.
Consequently

    t_A >= 2 d_1^2 alpha_1^6(1-alpha_1^2)
        = 8 alpha_1^6(1-alpha_1^2)
        > 6 (.49)^6 > .08.

The last strict inequality is elementary from (2),
and .49^3=.117649. It holds at any ancestor with
s=0. Therefore the separate t<=1/25 condition of
section 6a cannot be universal over magnetic coupling
at this fixed temporal coupling. At the isotropic
s=11949/5000 this particular output-side Haar projection
is unavailable. Section 6d obtains the isotropic lower
by averaging the input instead. The exact
joined moment (11) or the signed residual norm of
section 6a may be better targets if the t test fails.

### 6c. Orthogonal magnetic decomposition and the physical color projection

The obstruction in section 6b motivates a sharper sufficient
condition that separates the fluctuations of the common-frame
mean from the remaining centered interface dependence. For a
fixed open-corner row define

    F_C(g,Y)=H_C(g;Y)/mbar_C,
    eta_C(g)=E_lambda F_C(g,Y)-1,
    a_C(Y)=E_g F_C(g,Y)-1,
    zeta_C(g,Y)=F_C(g,Y)-1-eta_C(g)-a_C(Y).

Here E_g eta_C=0, E_lambda a_C=0, and both separate means of
zeta_C vanish. Set u_C=E_g eta_C^2,
e_C=||a_C||^2, w_C=E_g||zeta_C||^2, all norms under the
magnetic law unless indicated otherwise. Then t_C=u_C+w_C.
Expanding (10) gives the exact ANOVA decomposition

    D_open/(mbar_A mbar_B)
      = (1+E_g eta_A eta_B)
        + (a_A+E_g eta_B zeta_A)
        + (a_B+E_g eta_A zeta_B)
        + (a_A tensor a_B+E_g zeta_A tensor zeta_B).

The last three terms lie in mutually orthogonal subspaces of
L2(lambda_A tensor lambda_B), since they depend centeredly on
A alone, B alone, or both respectively. In the terms involving
eta, its scalar argument is the same shared g. The mean of
D_open/(mbar_A mbar_B) is at least 1-sqrt(u_Au_B).
Cauchy--Schwarz over g in the three centered terms gives

    e_joint <= [ (sqrt(e_A)+sqrt(u_B w_A))^2
                +(sqrt(e_B)+sqrt(u_A w_B))^2
                +(sqrt(e_A e_B)+sqrt(w_A w_B))^2 ]
                    /(1-sqrt(u_A u_B))^2.               (15)

Here we used the contraction by the common conjugation
average at (10), and assumed sqrt(u_Au_B)<1. For example,
uniform bounds e_C<=1/25, u_C<=1/200 and w_C<=1/10
suffice for e_joint<1/8. In (15) each first or second
square is below (.2+.023)^2 (since sqrt(1/2000)<.023),
the third is at most .14^2, and the denominator is at
least .995^2. This gives .119058/.990025<1/8. This admits
total interface variation t<=.105, exceeding the failed
electric-only threshold of section 6b. The separate mean
variance u is essential; it is zero at s=0.

One can use the common gauge projection explicitly to
sharpen (15). Let P_C denote conjugation averaging of all
three chord variables of corner C, and write
e_C^0=||P_C a_C||^2, e_C^perp=e_C-e_C^0,
w_C^0=E_g||P_C zeta_C||^2, w_C^perp=w_C-w_C^0.
The axis terms in the actual D of (10) are projected by
P_A or P_B, respectively. The mixed term uses the diagonal
conjugation action on both corners. All these projections
are orthogonal in the magnetic Hilbert space because its
measure is central.

Under conjugation the group center acts trivially, hence
all nontrivial irreducible spaces have dimension at least
three (integer spin). Decompose each corner's L2 space
into irreducible color representations with multiplicities,
including dimension one for the invariant subspace.
The singlet projection of a product of two vectors in
irreducibles of dimension d is zero unless the
representations are dual. In the matched case its norm is
at most the product of their norms divided by sqrt(d).
To see this, choose a unit maximally entangled singlet
d^(-1/2) sum_i e_i tensor J e_i, where J identifies
the conjugate representation. Expand each vector with
coefficients in the respective multiplicity spaces.
Contraction with the singlet is a sum of d products
of these coefficients divided by sqrt(d); Cauchy--Schwarz
gives the claimed bound. Distinct spin sectors of the
projected mixed term remain mutually orthogonal in the
tensor product of the two corner spaces.

Apply this first to a_A tensor a_B:
its projected norm is at most

    B = sqrt(e_A^0 e_B^0 + e_A^perp e_B^perp/3).

Apply it also at each g to zeta_A(g) tensor zeta_B(g)
and integrate the projected vector. Within each
irreducible spin sector, the squared bound after g
integration is the product of the two g-averaged squared
norms in that sector divided by its dimension.
Sum the orthogonal sectors and bound the nontrivial
ones by the product of sums. The resulting upper for
the projected mixed covariance norm is

    J = sqrt(w_A^0 w_B^0 + w_A^perp w_B^perp/3).

Thus the physically projected e_joint has the upper

    [ (sqrt(e_A^0)+sqrt(u_B w_A^0))^2
     +(sqrt(e_B^0)+sqrt(u_A w_B^0))^2 +(B+J)^2 ]
                    /(1-sqrt(u_A u_B))^2.               (16)

For a concrete alternative to the earlier t test, the
following five uniform open-corner moment bounds suffice:

    e_C^0<=.04, e_C<=.05, w_C^0<=.04, w_C<=.12, u_C<=.01.

The first two squared terms of (16) are each at most
(.2+.02)^2=.0484. With e_C^perp<=.05 and w_C^perp<=.12,
B<.05 and J<=.08. The denominator is at least .99^2.
The entire ratio is below .1137/.9801<.1162.
Thus these five bounds algebraically imply the original
true-return comparison at q=.42. However the numerical
u_C<=.01 premise is impossible at the isotropic benchmark
by the later section 6d. Retain the formula (16), not this
first example of its thresholds.

For revised targets, one possible set is

    e_C^0<=.03, e_C<=.04, w_C^0<=.04, w_C<=.12, u_C<=.04.

In (16), sqrt(.03)<.174, sqrt(u_C w_C^0)<=.04,
B<.038, J<=.08, and the denominator is at least .96^2.
The ratio is below .105516/.9216<.1162, giving q=.42.
A second set allows e_C^0<=.035, e_C<=.05, w_C^0<=.04,
w_C<=.12, u_C<=.03. Then sqrt(.035)<.188,
sqrt(.03*.04)<.035, B<.046, J<=.08, so the ratio is
below .115334/.9409<1/8, sufficient for q=1/2.
Neither revised set has been verified. The attainable
size of the five actual magnetic moment suprema is open.

All five quantities can be extracted from just
three-rim moments. Let M=mbar_C, m(g)=E_Y H_C(g;Y).
Define T(g,g') as above and

    T0(g,g')=E_(r Haar,Y~lambda_C)
                  H_C(g;Y) H_C(g';rYr^(-1)).

The exact identities are

    e_C+1 = E_(g,g') T(g,g')/M^2,
    e_C^0+1 = E_(g,g') T0(g,g')/M^2,
    u_C+1 = E_g m(g)^2/M^2,
    w_C+u_C = E_g T(g,g)/M^2 - (1+e_C),
    w_C^0+u_C = E_g T0(g,g)/M^2 - (1+e_C^0).

At s=0 the two fundamental single-rim contributions
from section 6b at the flat ancestor give a useful
projected control: class-averaging the translated
character over Y conjugation gives
chi_1(g)chi_1(Y)/2. Together these modes contribute
2 alpha_1^6 Var_k chi_1(g) to w_C^0, whereas their
unprojected contribution to w_C is
8 alpha_1^6(1-alpha_1^2). These are contributions of
specified orthogonal single-rim modes, not complete
bounds on the full w_C or w_C^0. Thus the projection
can remove most of the variation from the component
that caused the obstruction in section 6b. At nonzero
s the m(g) fluctuation and magnetic normalization
remain part of the calculation.

### 6d. Isotropic lower controls by averaging the input

The electric-only negative control extends to the actual
isotropic magnetic measure. Independent paper reviewer
03817c2a5 found the input-Haar projection giving the
isotropic t_C lower; the following derivation uses it with
the tighter N38h mean upper, and extends it to u_C.
Project in the *input*
rather than the output coordinates. Fix g and Y in
H_C(g;x,Y), and consider the function of x under product
Haar. Integrating two of its three input chords eliminates
their p factors exactly, since every p is a normalized
Haar convolution density. The projection onto the
fundamental single-rim modes for rims 12 and 13 of
H_C(g)-Hbar_C therefore has the same translated-character
coefficients as in section 6b. For any Y, the squared
Haar norm in x of its translated fundamental character
is one. Distinct centered input rim functions are
orthogonal under product Haar. Averaging the resulting
norm lower over g and over the actual magnetic law of Y
gives

    E_(x~Haar) [ M(x)^2 t_C(x) ]
       >= 8 alpha_1^6 (1-alpha_1^2) > 6 (.49)^6.

For the denominator, M(x)>0 and E_(x~Haar) M(x)=1,
because for fixed frames and Y each p is normalized in
x, and the same statement persists after integrating all
variables. The actual M equals the closed-corner magnetic
mean as noted in section 7. Its established N38h mean
upper (row-control.csv line 50) is less than 36/25=1.44.
Consequently E_x M^2 <= (sup M) E_x M < 1.44.
The necessary supremum of the separate interface ratio
therefore satisfies

    sup_x t_C(x) > 6 (.49)^6/1.44
                 = .083047723206/1.44 > .0576.

In particular the C1 target t_C<=.04 is false at the
actual isotropic beta_t=beta_s=11949/5000. This is a
failure of that sufficient test, with no negative
conclusion about the full two-corner comparison.

For a distinct bound on u_C, repeat the argument for
the magnetic mean m(g;x)=E_lambda H_C(g;x,Y). Its
projected fundamental input coefficient acquires one
additional alpha_1 by central integration in Y. Thus

    E_(x~Haar) [M(x)^2 u_C(x)]
       >= 8 alpha_1^8 (1-alpha_1^2) > 6 (.49)^8,

and

    sup_x u_C(x) > 6 (.49)^8/1.44 > .0138.

This rules out the original example u_C<=.01 in
section 6c, and also any target u_C<=.005 there, even
without bounds on the other moments. The revised numerical
targets of (16) allow larger u_C. The lower controls use
only two orthogonal input modes; they cannot determine
the actual supremum or which revised targets are feasible.
Equations (11), (15) and (16) remain valid sufficient
contractions.

### 7. Rim cutoff and one-link tensor inputs for (11)

Expand the rim kernel in characters as p(u)=sum_(n>=0)
d_n alpha_n^2 chi_n(u), and let p_K keep n<=K. In (9)
replace all six p by p_K and keep the radial k and all
frame integrations exact. The finite kernel is precisely
the physical electric restriction to rim twice-spins
<=K, with radial spins forced by the frame integrations.
At vertex 0 and 1 all allowed fused channels are included;
the four nonshared radial labels at each other site are
bounded by 2K and the shared radial label is bounded by
4K by the pair fusion rule at vertex 1. Keeping only
physical path labels <=K is a different regulator.
Neither regulator discards multiplicity of admissible
intertwiners. The truncated character density p_K can
have negative values. It is used for a linear operator
approximation, and no conditional law is normalized
using its pointwise values.

Fix the six input chords and all frames in (9).
The six Y variables have independent magnetic law.
Write

    L  = sup_h ||p(hY^(-1))||_(L2(lambda_one)),
    L_K = sup_h ||p_K(hY^(-1))||_(L2(lambda_one)),
    Delta_K = sup_h ||(p-p_K)(hY^(-1))||_(L2(lambda_one)).

A telescoping difference of the six factors and the
product-measure L2 norm bound the error for those frames by
6 Delta_K max(L,L_K)^5. Integrating every frame, using
Minkowski, proves the uniform full electric row error

    sup_x ||D(x,.)-D_K(x,.)||_lambda
                         <= 6 Delta_K max(L,L_K)^5.       (12)

This also holds for D_open. Here D_K denotes the rim
restriction of this section. For a quick upper use the
single-chord density ceiling exp(|s|)/z(s) times the
Haar squared norms sum_n d_n^2 alpha_n^4, with the
sum restricted to n>K for Delta_K.

A sharper directed upper is available at nonnegative s.
The square of either p or p_K, or of p-p_K, has a character
expansion with nonnegative coefficients by the elementary
SU(2) product rule. Convolving with the central
probability lambda_one multiplies its nth normalized
matrix coefficient by c_n(s)>=0. Every character
chi_r(h) is at most d_r, attained simultaneously at
h=I. Thus L^2 is exactly

    sum_(n,m>=0) d_n d_m alpha_n^2 alpha_m^2
        sum_(r triangle n,m) d_r c_r(s).                (13)

The same positive sum with n,m<=K gives L_K^2 and
with n,m>K gives Delta_K^2. In particular L_K<=L.
The remainder of (13) is bounded by replacing c_r(s)
by one and using sum_(r triangle n,m) d_r=d_n d_m.
The remaining tail is the square or the marked-index
union bound of the factorial summable weights
d_n^2 alpha_n^2. Formula (13) requires no large
spin-network contraction.

For a single open corner at fixed shared frame g the same
three-factor proof gives

    sup_(x,g) ||H_C(g)-H_(C,K)(g)|| <= delta = 3 Delta_K L^2,

and both norms are at most L^3. Rotation of the second
Y argument is unitary in the magnetic reference. Thus
each of the unnormalized T(g,g'), T0(g,g') and
m(g)m(g') moment approximations errs by at most
2 delta L^3, uniformly, by Cauchy--Schwarz on the
difference of products. This also bounds every averaged
same-g or independent-g term above. A difference of two
such moments incurs at most 4 delta L^3 before using
their signed coefficient representation. The mean M
itself incurs at most delta. The full M equals the
ordinary closed-corner row mean, since the magnetic
measure is invariant under common conjugation. For the
isotropic coupling the existing N38h directed table
`ledger/evidence/YM-N38h/row-control.csv`, line 50,
column mean_lo supplies the coarse independent lower
M>14/25: its recorded value is
85059860288071565772419/151115727451828646838272.
This bound can be used when forming the ratios in
section 6c. These estimates account for all unretained
rim channels in a proposed directed validation of the
five moments.

For (11), each one-link mean is a central convolution:

    m(h) = integral p_K(hY^(-1)) lambda_one(dY)
         = sum_(n<=K) d_n alpha_n^2 c_n(s) chi_n(h).

For the two-replica product use h,h' determined by x
and its two sets of frames. Its exact input matrix is

    T(h,h') = sum_(n,m<=K) d_n d_m alpha_n^2 alpha_m^2
       sum_(r triangle n,m) c_r(s)
         Tr[(D^n(h) tensor D^m(h')) P_r^(n,m)].

These follow by inserting the central one- and
two-representation Haar integrals and cyclically
permuting the trace of each rim argument. All coefficients
are nonnegative before the potentially signed matrix
traces. Contract three m or T terms through the two
nonshared frame integrals of a corner. Join the two
corners only at their shared g or (g,g') indices. With
the relative r for the second moment, conjugate its
second y argument before evaluating T. Each frame
integral is again a product of spin matrices integrated
against k, so a rational Casimir-projector or binary-spinor
recoupling implementation suffices. A GPU implementation
can independently contract the two corners and then
join their shared frame indices, with no storage of a
full six-chord Gram. This gives a direct computational
target for the actual-return criterion, with error
(12) paying omitted rim channels. Pass of the sign
still requires a uniform directed row enclosure.

## Stage A exact arithmetic acquisition and independent check

The primary source froze at 817403b08, before acquisition.
The independently generated Qwen-assisted exact reader was
frozen at bb41598c8 (with raw/model and pre-data Codex
repairs distinguished). The separate Mac replay at
2bb55fb88 passed all 58 comparisons; its verdict is in
`ledger/evidence/YM-N41r/verdict.json`.
The primary ran once within the registered 60-second and
128 MiB memory cap on a single niced desktop CPU. Its
sealed output `ledger/evidence/YM-N41/scalar-primary.csv`
has SHA-256
9fa25d4cbf565a69f54dff3e3edddf80d573db1473dbbd41b4ceef999f3af975.
There were 76 comparisons: 71 passed and five returned
zero-gap failures. The frozen primary therefore exited
one. No source correction or retry was made.

The five failures are entirely due to requiring strict
comparison against a *closed artificial endpoint*:

| Primary check | Exact endpoint equality |
|---|---:|
| H0 term1 lower | 1427/2000 |
| H0 term1 upper | 357/500 |
| H1 term1 upper | 119/250 |
| H2 term1 upper | 357/1000 |
| H3 term1 upper | 357/1250 |

All these are positive multiples of w. The actual exact
w=142778601/100000000 lies strictly between 1427/1000
and 357/250, as the primary independently checks with
positive rational margins. Thus each endpoint equality
implies the strict bound at the physical coupling.
The paper proof only needs the latter. Section 2 has
been clarified accordingly. The predicted all-primary
pass outcome nevertheless failed, and no failed row
has been suppressed or rewritten.

All direct coefficient comparisons from the distinct
48-term positive Bessel series passed, as did the
factorial envelope arithmetic, standard deviation and
mean inequalities, and final E, v and q tests. The
independent checker also passed all its inequalities.
This completes the Stage A rational verification subject
to the documented endpoint interpretation. It does not
execute B0, C0 or any double-corner row test. Both Stage A
machine slots were released.

## Stage B0 rank enumeration and independent verification

Primary rank-only source 9e09ee3f7 and independently
generated character-convolution source 5c62a6701 were
frozen ahead of the first and only primary execution.
The registered CPU run exited zero and every prediction
passed. The complete label table includes all 179196
path-label tuples across caps 0,1,2, including zero-rank
ones, with all endpoint fusion lists. Its SHA-256 is
99a58ed42185a098683bf8fd5b782887b5d154c83f461a63f9b3128db6b30af7.
The small aggregate table
`ledger/evidence/YM-N41/rank-summary-primary.csv` retains
the exact numerical results (hash in the registration).

| Physical path cap | Admissible labels | Full rank | Mutated rank | Theta rank |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 1 |
| 1 | 64 | 113 | 64 | 4 |
| 2 | 2429 | 10199 | 5161 | 11 |

The deliberate mutation sets all intermediate fusion
channels larger than the physical cap to zero. It
drops 49 physical states at K=1 and 5038 at K=2,
despite keeping every physical path-label tuple.
The full endpoint fusion maxima are 2K at both vertices.
The scaled control label with shared spin zero has full
multiplicity 1,4,9 and mutated multiplicity 1,1,4.
The two-face theta subgraph has precisely the registered
ranks 1,4,11. At K=2 the full physical upper-triangular
Gram would already have 52,014,900 entries. This favors
investigating the common-frame three-rim contraction of
sections 6--7 before committing to a dense Gram
coefficient table. No magnetic Gram has been computed.
An independently generated Qwen character-weight singlet routine
and separate incidence driver (frozen at 5c62a6701) reconstructed
all 179196 label rows on the Mac. The complete 6,277,032-byte
table and the aggregate CSV were byte-identical to the primary,
including the fusion mutation and theta controls. Both SHA-256
digests matched. See independent receipt 9420704a5. Both CPU
slots released.

## Stage C0 rim-tail arithmetic and independent verification

After the primary source froze at 5ff708e14 and the independent
positive-character checker at 09a2c3528, one registered C0
execution passed all three consecutive monotonicity tests,
exit zero. The four exact rational result rows are in
`ledger/evidence/YM-N41/rim-tail-primary.csv`, with hash in
the registration. These are rigorous truncation allowances
from the positive pair sums in (13).

| Rim cap | Full two-corner row L2 loss upper | Single open-corner row L2 loss upper |
|---:|---:|---:|
| 2 | .797456 | .098314 |
| 3 | .051205 | .006313 |
| 4 | .002262 | .000278836 |
| 5 | .000072745 | .000008969 |

These decimal uppers are rounded outward from the exact
primary fractions: compare the full loss rational directly
with the displayed value and compare 9 Delta_K^2 L^4
with the square of the single-corner displayed value.
Every comparison is strict. The latter column controls
the uniform pre-averaging one-corner row error
3 Delta_K L^2. It also gives an unnormalized two-replica
single-corner moment error at most 6 Delta_K L^5, equal
to the displayed full two-corner allowance. Since M>.56
at the isotropic coupling, cap five can give per-moment
ratio errors of order 2.4e-4 before signed differences and
denominator errors, while cap two is too loose for the
planned score targets. This is the regulator-error
arithmetic, with no computed interacting row moments or
uniform row sign. Independent Mac replay (ac8df6ae0) used a separate
Qwen-assisted Bessel recurrence and unordered-pair sum driver,
and matched all 28 exact rational result fields. Both CPUs
were released.

## Stage D0a cap-one exact common-frame moments

The first direct shared-frame engine is implemented in
`ledger/evidence/YM-N41/common_frame_cap1.py`. It uses
symmetric-power isotypic Casimir projectors for central
frame integrals, and exact sparse matrix-entry polynomials
after integrating the two independent nonshared frames
for active rims 12,13. Both replicas use the appropriate
same or independent g and the same r for all rotated
output chords. Details and the immutable table are in
`ledger/evidence/YM-N41/D0a-cap1-registration.md`.

With primary b2f650e8b and independent Cartesian reader
7a34bd8e7 frozen, one primary CPU run passed 111/111
analytic controls, exit zero. Its sealed 288 rational
moment fields are in
`ledger/evidence/YM-N41/D0a-primary.csv`.
Controls include the one-rim Haar formulae, the complete
two-face theta shared spin J=2 contribution beyond the
cap K=1, the difference between collinear and crossed
input rectangle modes, and exact conjugation and
detour-interchange identities. The independent Cartesian reader's 288 raw fields
matched byte-for-byte, with the same SHA-256, at
28c8d7fe3. The independent run first exited one after
computing all fields because an extra mutation assertion
incorrectly predicted zero contrast after separate output
rotations. That output and failure were preserved. An
assertion-only correction frozen at cbd4786ce gave a
passing independent rerun with identical raw CSV. The
mutated contrast is alpha_1^12 (1-alpha_2)^2, distinct
from the true alpha_1^12 (4+4 alpha_2^2/3); the
independent rotations retain some common-frame covariance.
This is independent exact algebra by separate readers
of the same Codex family. These are exact algebraic
fixtures (Haar or formal central moment coefficients),
not a run at the physical isotropic coupling and not a
uniform enclosure. No rim 23 or cap two data were
acquired in D0a.

## Stage D0b cap-one full three-rim exact moments

The complete open corner includes rim 23, which prevents
the factorization over n2,n3 used in D0a. The new staged
spin-tensor engine
`ledger/evidence/YM-N41/common_frame_three_rim_cap1.py`
integrates n2 on P12 P23 first, then n3 after multiplying
P13. It represents the resulting H_g in the product of
the constant and four fundamental spin matrix entries
on each Y chord, and polynomials of degree at most
four in the four shared g matrix entries. Same-frame
two-replica moments require degree up to eight in g.
Central integration is via sparse shifted Casimir
projector columns in fixed magnetic-weight blocks.
The common output rotation is projected across all
three Y feature factors before taking the two-replica
bilinear form. The exact fixture table and execution
limits are fixed in
`ledger/evidence/YM-N41/D0b-three-rim-cap1-registration.md`.

The registered primary 0f496826b and independent Cartesian
source 7763e0b17 froze before acquisition. The primary
completed in 5.83 seconds, at maximum resident 21404 KiB,
exit zero, with 36/36 internal analytic controls passed.
The sealed 180 exact fields in
`ledger/evidence/YM-N41/D0b-primary.csv` include 54
two-rim regression fields, all of which independently
match the sealed D0a table, and 126 full-three-rim fields.
The independent full-three-rim Cartesian reader matched
all 180 raw fields byte-for-byte, receipt 5807d08fd.
It also reproduced the 54 regression fields and a
complete independent 288-field D0a replay. Independent
runtime 4.24 seconds, maximum resident 19188 KiB.
Both independently written implementations are of the
Codex family. All coefficients in this table are Haar or
formal central spin coefficients, not physical isotropic
Bessel values. No cap two or CUDA C++ calculation was
run.

## Stage D0c physical-coefficient diagnostic

The D0b spin engine is unchanged. The new wrapper and
registration frozen at 088015385 specialize its ten
cap-one fixture rows to the actual isotropic Wilson
coupling by rational lower-grid Bessel coefficients.
For each n<=8 the coefficient error is at most
2e-20. The central density correction is a finite
character sum of L1 norm at most 285 times this
coefficient error. Telescoping the six rim factors
and eleven probability factors gives a common
absolute error below 1e-12 for each unnormalized
cap-one moment. The registered ratio error bound
uses the positive mean interval and signed
differences of moments. See
`ledger/evidence/YM-N41/D0c-physical-cap1-registration.md`.
Both independent sources 55d1d753e and f04c51cdf froze
before running the primary. The single primary run
passed 74/74 controls (exit zero) within 12.53 seconds,
max RSS 20256 KiB. Its nine exact coefficient records,
60 exact raw moments, and 80 directed interval records
are preserved in D0c-coefficients-primary.csv,
D0c-primary.csv and D0c-ratios-primary.csv, respectively,
under the N41 evidence directory (seals in the registration).
Independent Cartesian receipt a7d193c32 records
byte-identical nine coefficient rows, sixty raw
moment rows, and eighty interval rows. A third
local-Qwen-assisted coefficient-only recurrence
independently matched all nine rounded ratios
with intersecting enclosures (f24df2bd0). That
third reader did not compute moments. The
two moment engines are independently written
implementations of the Codex family. The common
raw absolute error is below 9.827e-13; the normalized ratio interval
widths are all below 9.78e-12.

For the full-three-rim fixtures the following are
directed upper endpoints rounded outward to six decimals.
The conjugate and swapped rational rows have the same
raw moments as the base rational row.

| Input | e_closed | e_open | u | w_invariant | w_total | t |
|---|---:|---:|---:|---:|---:|---:|
| flat | .025576 | .025576 | .024619 | .008898 | .058709 | .083328 |
| center-flip | .026834 | .026834 | .000304 | .011545 | .085503 | .085807 |
| collinear | .008386 | .033802 | .049446 | .015806 | .075787 | .125232 |
| orthogonal | .000743 | .025715 | .027078 | .014218 | .081958 | .109035 |
| rational | .002288 | .027148 | .021457 | .013381 | .079300 | .100757 |

The exact collinear cap-one u interval lies above
.04944. These data explain why allocating only .04
for u may be costly, although a cap-one lower does
not rule out a full-spin ratio bound. An alternative
prospective allocation of (16) is
e_closed<=.03, e_open<=.04, w_invariant<=.025,
w_total<=.10, u<=.06: the right side is bounded by
[2(.174+.039)^2+(.038+.063)^2]/.94^2
=.100939/.8836<.1162, sufficient for q=.42.
All cap-one fixture upper values pass these revised
targets. Neither the uniform input suprema nor the
full-spin version of the allocation has been enclosed.
Cap-one values do not supply the K=5 truncation or a
uniform row enclosure.

## Stage E0 rational spin recoupling for larger rim caps

A degree-eight total Casimir tensor was feasible for cap one,
but its size grows exponentially with larger K. The replacement
primitive in `ledger/evidence/YM-N41/su2_rational_recoupling.py`
uses exact unnormalized symmetric powers (Gram diagonal
1/binom(n,i)), highest-vector Clebsch--Gordan intertwiners,
lowering, and rational dual maps. At most one output
matrix entry per product spin channel survives the magnetic
weight constraints. This avoids constructing a giant
reducible Casimir tensor. The inverse orientation normalization
is explicit and tested. The E0 registration also includes
matrix-element products through spin labels n,m=12 and
all fundamental-entry monomial regressions through degree eight.

Primary 0f11ee7e9 and independent Cartesian 4ec0d0557
were frozen before acquisition. The primary passed all
5569 internal exact controls in 3.58 seconds (max RSS
16628 KiB), exit zero. Its complete 1800 matrix-entry
pair integrals, at Haar and formal central coefficients,
are in `ledger/evidence/YM-N41/E0-pairs-primary.csv`,
with SHA-256 in the registration. Independent Cartesian
receipt c31a3a151 matches all 1800 forward pair entries
byte-for-byte (1578 zero entries). That reader validates
the registered low-label pair table and its own scalar,
trace and support tests. The larger-label, inverse
orientation and cap-one Casimir controls were internal
to the primary. This validates a small
algebraic primitive and does not acquire cap-two physical
row moments. The next label-block streamed architecture
and rational common-singlet color basis are in
`ledger/evidence/YM-N41/E1-cap2-cap3-streamed-moment-design.md`.
The independent modular CUDA axis primitive can eventually
consume its coefficient tables after their own validation;
no GPU production or large dense Gram is authorized here.

## Stage D0d independent spin extraction adapter

The D0d uniform cap-one chart author has a separate
invariant interpolation packet selecting 99 exact
quaternion triples. The spin extraction adapter
`ledger/evidence/YM-N41/d0d_spin_rows.py`
is frozen at 6c5c4f7e5 with the selected table's
locked SHA-256 and three fixed 33-row batches.
It reuses the verified D0c physical coefficient grid
and full three-rim spin engine, independently of the
Cartesian evaluator. The complete independent rank replay 660aa20c5 and
Cartesian adapter 6bf5e398b preceded all three registered
spin batches. Every batch passed within its own limits,
for all 594 raw moment fields and positive mean controls.
The sealed combined table hash is
c795a885238ae02ad47e913808ecec318ea1ea1d46da1e0311150739027da154.
The original per-batch hash, runtime and receipt are in
the evaluation registration. All resources released.
The PI compared all 594 exact spin and Cartesian raw
fields byte-for-byte before authorizing the independent
rational row-pivot coefficient solver fb6c2b304.
That solve passed 594/594 matrix residuals, all 84 mean
degree zeros, all 42 prior D0c full-rim fixture values,
and the signed orientation contrast. Exit zero in
2.57 seconds, peak RSS 18592 KiB. Its complete sealed
594-coefficient table hash is
22fb865898ed7ff048330f9d6e633f2164d839ace9f491a9885dc09f9ebeaa53.
The independently frozen Cartesian Bareiss solve was
executed locally by the PI and passed all residual,
mean-degree, prior fixture, 18 direct held-out and
orientation controls. Its 594 coefficient rows match
the spin/Gaussian result byte-for-byte with the same
hash above. This is exact algebra reproduced by
independent implementations of the same Codex family.
Under the invariant basis/rank premise, all six
cap-one moment polynomials are thus available for
the separately registered signed-range cover.
No uniform sign or untruncated result is inferred
from the coefficient extraction.

## Stage E1a sparse irreducible H and compact color projection

The E0 recoupling primitive is used in a complete
cap-one sparse H coefficient engine at frozen 61388df52,
`ledger/evidence/YM-N41/common_frame_recoupled.py`.
The two nonshared frames are eliminated by central
representation pair tensors, with magnetic weight
selection. All g matrix products are recoupled into
irreducible labels. The output Gram applies its three
one-chord axis factors successively. The common
conjugation basis converts each retained rim matrix
entry to local color channels, projects through their
unique trivalent singlet when admissible, and stores
the scalar shared-frame coefficient of that singlet.
This first regression expands the compact projected
function back before its factored Gram contraction.

One registered CPU run passed all 126 internal controls
and reproduced all 180 exact D0b raw fields byte-for-byte,
including the complete three-rim moments. D0b's already
known independent result was the explicitly registered
regression reference. Exit zero, 5.56 seconds, max RSS
18688 KiB. The exact output and occupancy table are
E1a-primary.csv and E1a-stats.csv in the evidence
directory. Across the thirty algebraic rows the maximum
nonzero counts were 771 for H, 96 for compact PH and
309 for expanded PH. The cap-one occupancy is much
smaller than the corresponding naive dense dimensions.
These results validate a future modular exporter
interface; no cap-two output or physical higher-cap
moment has yet been computed by this engine.

## Stage E2a exact physical cap-one host bundle

The cap-one recoupled H and compact common-singlet PH
are now exported with local rational Gram maps and
means in the coordinated E2 modular axis ABI. The
registered exporter 0a2b5f009 ran once, exit zero,
in .54 seconds with peak RSS 19192 KiB. The exact
physical rational three-rim fixture uses forward
basis sizes y=5, g=55 and compact projected basis
15. Its sparse nonzero counts are H771, PH96,
Wy11, G517, W0 77, my3 and mg15. The exact seven
array files and their seals are recorded in the
original public manifest
`ledger/evidence/YM-N41/E2a-host-manifest.json`;
the large arrays remain in the private evidence
archive.

A separately frozen exact CPU consumer b7002049c
passed all manifest, grid, shape, Gram and hash
checks and recovered the six raw D0c physical
reference moments exactly from the arrays, including
the compact PH/W0 contraction. This validates the
mathematical host representation and its compact
common-singlet Gram for the cap-one fixture. The
independent modular GPU packer can now be verified
against those exact data after its own preflight.
No GPU computation, cap-two physical bundle,
uniform row sign or full-spin bound was acquired
by this export. The CPU slot was released.

## Stage E1b restricted cap-two exact moments

The irreducible recoupled H and compact color projection
have now run at cap two on one- and two-rim subsets,
with all six raw moments at Haar and formal central
coefficients. Primary c4da66fc4 and separate Cartesian
reader 94bd27174 froze before the only primary run.
The exact registered 108 fields and eighteen sparse
occupancy rows are E1b-primary.csv and E1b-stats.csv.
Exit zero, 22/22 internal checks, 57.02 seconds, max
RSS 166832 KiB. All 54 one-rim fields reproduce the
separate higher-spin character reference 0e2f35c2d.
The two-rim flat exact theta sum includes the shared
J=4 channel beyond rim cap two, and its deliberate
omission fails the positive coefficient control.
The independently written Cartesian reader receipt
143dd7a12 reproduced all 54 new two-rim rational values.
Its first run wrote the complete correct table but
failed an extra inherited cap-one separate-rotation
assertion whose expected zero contrast was already
incorrect in D0a. The original failed run remains
archived. An auxiliary-assertion-only correction at
e54d21cee reproduced the raw cap-two table
byte-for-byte, with no moment formula changes.
The joint one-rim and two-rim comparisons therefore
match all 108 primary fields exactly. These are
different same-family algebraic implementations.

The maximum observed counts were H1105, compact
projected H232 and expanded projected H1105 on
these restricted fixtures. The larger CPU memory
cost reflects exact rational pair and Gram caching.
A full cap-two host bundle plus the separately
validated modular axis consumer is preferable to
forming a dense three-rim CPU Gram, but its
actual assembly and memory costs still need
validation. No full-three-rim cap-two, physical
higher-cap coupling or GPU run occurred here.

## Stage E2c-host complete cap-two capacity export

The full cap-two physical rational-input host array
assembly is now implemented by streaming disjoint
rim-spin label blocks. The frozen source 8a004d195
and separate capacity-only scope 57ad7fb58 avoid
any dense CPU moment contraction. Before executing,
the independent structural audit source a86270ac2
and refinement 3ce014116 were frozen. The single
primary run completed all 27 labels and 54 original
chunks, then exact ordered merges and local
Gram/mean maps, exit zero in 63.48 seconds at
peak RSS 98168 KiB. Registered limits were
300 seconds and 512 MiB, no GPU. The exact public
manifest and block-stats receipt are
E2c-cap2-host-manifest.json and E2c-cap2-block-stats.csv
in the N41 evidence directory; the complete arrays
and chunks remain in the private evidence archive.

The full cap-two bundle has dimensions y14, g285,
projected99, with 43038 sparse H entries and 1905
compact PH entries. The corresponding dense
dimensions would have been 782040 and 28215.
The largest label block is (2,2,2) with H16191
and PH525; largest nonshared partial 8028.
All seven final ABI arrays total about 27.6 MB.
These capacity observations support feasibility
of streamed coefficient assembly at this fixed
cap and rational input. They do not certify the
mathematical values of all H/PH coefficients.
Independent structural receipt e41305211 passed
all exact 54 chunk merges, 27 block counts, index
bounds, allowed local and shared spin labels,
projected inventory, coefficient grid, fixture,
file hashes, reduced rational keys, mean columns,
Gram symmetry, weight and compact color support.
A distinct full cap-two mathematical reference
and exact scalar consumer comparison are still
required before relying on its physical moments. No cap-two moment or uniform row sign
was calculated in this capacity stage, and no
GPU acquisition occurred. CPU released.

## Not done / not checked

Stage A rational checks are complete with the recorded
endpoint-comparison exception. No GPU acquisition was
made. The initial two-face paper argument and
shared-frame formulas (11)--(14) were accepted by the
independent same-family reviewer 03817c2a5. Cross-family
paper review and review of the newer (15)--(16) and
u_C obstruction remain outstanding. The full six-face rank at path caps 0,1,2 has been
enumerated and independently reproduced exactly. Its magnetic
Gram and connected sign have not been evaluated. C0 rim-tail arithmetic passed with independently
matching exact fields. In particular the full two-corner graph,
arbitrary spatial pins, and the row-sum gluing bound of
the N38ja Opus audit are open. The fixed-link temporal
stride here is not the fixed physical stride required
along a continuum sequence.

## Recommended next contraction sequence

The verified rank counts distinguish the dense physical Gram
from a smaller calculation through the actual common frame.
With 10,199 states at physical path cap two, even an
upper-triangular dense table has 52,014,900 entries, before
expanding any signed coefficient of the magnetic Bessel series.
Keeping only a single invariant at the interface would reduce
the rank almost by half, but the mutation control proves this
loses genuine states. Instead:

1. The C0 rim-tail preflight is complete and independently
   matched. Cap five gives the smallest registered loss;
   select the moment-test cap prospectively from the certified single-corner
   error 3 Delta_K L^2 and six-rim error 6 Delta_K L^5.
2. Contract one corner's five unnormalized moments from
   section 6c, through its two nonshared frame integrals and
   the common frame replicas. Before an expensive global
   row enclosure, compare exact Haar and magnetic fixture
   rows against an independently implemented tensor contraction.
   The staged K=1,2 engine design and CUDA C++ contraction plan
   are specified in
   `ledger/evidence/YM-N41/common-frame-moment-registration.md`.
   In a two-replica contraction the input degree in each
   of the three quaternions is at most 2K for rim cap K.
   Within each single replica and each corner the shared
   frame degree is at most 4K: p on rim 12 or 13 contains
   that frame once, and p on rim 23 twice. Joining the two
   corners permits shared channels up to 8K per replica. In
   a same-frame two-replica moment, combine their degrees
   before projecting (up to 8K for one corner). Never
   truncate a coupled frame to the degree of a single
   factor. Thus one can enumerate local frame fusion indices
   without storing a full physical basis Gram.
3. Evaluate the signed differences before normalization.
   For the independent-frame T moment U, its common-rotation
   version U0, same-frame versions V,V0 and mean-square
   moment Z=E_g m(g)^2, the five scalar tests of (16) are

       U0 <= (1+e_closed) M^2, U <= (1+e_open) M^2,
       Z <= (1+u) M^2,
       V0-U0-Z <= (w_invariant-1) M^2,
       V-U-Z <= (w_total-1) M^2.

   Here bounds on the right refer to the proposed constants,
   not measured values. Apply the directed full-rim error
   before deciding the inequalities. These are polynomial
   tests without denominators. Simultaneous conjugation of
   the input and centrality of the frame and magnetic
   measures leave every single-corner moment invariant,
   so the three-input invariant charts of N38ja can be
   adapted. A successful single-corner proof with either
   revised threshold package in section 6d would establish
   the complete connected two-corner sign.
4. If these separable bounds fail, the same local tensor
   outputs feed the exact joined moment (11), with the
   common rotation in both corners. Check the directly
   signed criterion E_lambda D(x,Y)^2 <= (1+E) mu(x)^2
   uniformly in all six input chords. This is a stronger
   calculation and still retains the relative rotation.
   A failed sufficient one-corner target does not imply
   failure of this actual row comparison.

## Resume here

Ask an independent model family to inspect the all-spin
orthogonality, the estimates for the J=0 and J=2
channels and the true-return half-weights, and to write
a fresh rational-bounds reader from the registration.
Independently construct the small fusion-rank and
Gram controls before committing to a CUDA calculation.
A rigorous tail for K=2,3 is an inexpensive discriminator
for the full two-corner route. If the tail is too large
for (8), raise the cap or improve the tail estimate in
a new registration; do not drop the open-channel
multiplicities.
