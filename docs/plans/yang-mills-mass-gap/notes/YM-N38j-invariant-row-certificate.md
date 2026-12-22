# YM-N38j. Invariant algebra for the isotropic signed row test

## Result

The N38i Cartesian cover acquired a nontrivial partial certificate
but exhausted its time cap. A direct invariant-polynomial certificate
has a smaller set of variables and tighter interval ranges by
construction. It can be checked exactly by expanding each of the 47
physical feature polynomials in scalar and dot invariants and one
oriented triple product. The proposed cover has only two orientation
charts. It preserves the signed mean-variance dependence and each
quaternion's unit-norm constraint in every monomial. No conversion or
cover data were acquired for N38j.

## Labels

- **Derived conditional reduction:** coordinate domain and exact
  verification procedure below, subject to the N38g/h analytic
  premises and the same all-spin charge used in N38i.
- **Design only:** exact conversion, interval cover, and suggested
  extensions. No inferred positivity, continuum result, new
  measurement or claimed independent review.

## Evidence

Use the actual Wilson magnetic Gram and the same 47 features,
temporal coefficients and isotropic point as N38i, with d=7116/10^6.
The sufficient polynomial remains

    P=(u-4d)² - 8 V,

where u is the truncated electric row mean and V is its variance.
The prior D floor and common L²-tail charge imply u-4d>0. Thus
a positive polynomial certificate implies the true normalized
row variance threshold 1/8. The N38i primary stopped at its
registered wall cap with 891 recorded pass leaves and 1976 pending
subtrees. This follow-up is a different coefficient representation,
not a resumption or change of that run.

### 1. Exact polynomial conversion

Write q_i=(a_i,w_i) with w_i in R³. Let g_ij=w_i·w_j for i<=j
and T=det(w_1,w_2,w_3) with a fixed orientation. Their weighted
multidegrees in the chord coordinates are

    deg(a_i)=e_i,   deg(g_ij)=e_i+e_j,   deg(T)=e_1+e_2+e_3.

For i=j the dot invariant has degree two in chord i. All 47
raw features are homogeneous in each chord, the degrees being the
outer labels of the corresponding six-path coloring, no greater
than two. Verify this fact directly from the supplied Cartesian
terms before the conversion.

For a feature of multidegree n, enumerate every monomial in the
ten generators with weighted degree exactly n. Restrict the power
of T to zero or one, since T²=det(g) holds as a polynomial identity
even before the unit-sphere restriction. Expand each candidate
in the twelve Cartesian variables. Solve the finite rational
linear system for the target feature coefficient dictionary.
No claim about the completeness of the generated invariant
monomials is needed if the direct exact polynomial equality
is checked. Failure to find such a representation halts the
packet as unresolved.

For a simple exact solver, order Cartesian exponents
lexicographically, maintain an independent list of candidate
column polynomials with normalized leading coefficients and
their rational invariant-monomial representations, and reduce
each candidate against the saved pivots. Discard a dependent
candidate only when its Cartesian residual is exactly zero.
Obtain the representation of the target by the same reduction.
Then expand the final selected invariant combination afresh
and compare every Cartesian coefficient with the original
integer target. This final equality is the evidence; a
dimension count or a small numerical reconstruction error alone
is insufficient.

The verifier may obtain a different exact representation.
The common data for downstream enclosure checking are the frozen
primary invariant dictionaries with their exact expansion identity,
rather than equality between two independently chosen bases.
The verifier must independently reconstruct the Cartesian equality
of every retained dictionary before using it.

Substitute g_ii=1-a_i² only after this exact unrestricted
polynomial comparison. Construct the directed signed quadratic
form P in the invariant features: retain the exact constant
identities, all signed covariance entries, and both terms in
every off-diagonal pair. Apply T²=det(g) and the unit diagonal
substitution to the resulting combined polynomial. The
substitution order can be fixed in the source to make the
coefficient enclosure comparable across readers. Coefficient
intervals must retain the original Bessel/Gram errors. Keep
terms of both signs.

### 2. Compact invariant domain, including degeneracies

Let r_i=sqrt(1-a_i²). Introduce the three independent normalized
dots b=(b_12,b_13,b_23), and let

    D(b)=1+2b_12 b_13 b_23-b_12²-b_13²-b_23².

For a_i in [-1,1], b_ij in [-1,1], D>=0, and orientation
s=+1 or -1, set

    g_ij=r_i r_j b_ij (i<j),
    T=s r_1 r_2 r_3 sqrt(D),
    g_ii=r_i².

The normalized dot matrix B with diagonal one and off-diagonal
b_ij is positive semidefinite exactly on this domain. Its
one- and two-row principal minors are nonnegative by the
ranges, and its determinant equals D. Any PSD B is the Gram
of three unit vectors in R³. Their overall orientation can be
reversed without changing B, so both signs of the determinant
are realized when D>0. Scaling their vectors by r_i gives
a physical triple of unit quaternions with the stated invariants.
If D=0, both signs give the same zero determinant. Conversely,
each physical triple with all r_i>0 determines normalized
unit imaginary vectors. If r_i=0 for any i, assign arbitrary
unit vectors for the zero components and form the normalized
Gram of all three. Its dots involving the chosen vectors are
multiplied by zero, hence the original invariants are preserved.
There is no division in the forward parametrization, including
at r_i=0 and D=0. Thus these two copies of a compact domain
cover every invariant triple.

Hadamard's inequality gives D<=1 on this domain. In a box
the interval upper D<0 proves it exterior; if the interval
straddles zero, retain the box and replace the evaluated D range
with its intersection with [0,1]. This remains an enclosure
of all physical configurations in that box.

### 3. Dependence-preserving monomial bounds

After substituting g_ii, a monomial from the signed invariant
polynomial is

    prod_i a_i^p_i * prod_{i<j} g_ij^h_ij * T^k.

Set q_i = sum_{j≠i} h_ij + k. Substitution in Section 2 gives

    s^k * prod_i [a_i^p_i (1-a_i²)^(q_i/2)]
        * prod_{i<j} b_ij^h_ij * D^(k/2),                  (1)

where h_ij are the nonnegative integer exponents of the
normalized-dot variables b_ij.

Each scalar factor in square brackets has a sharp one-variable
interval range. On the positive half-axis its square is
a^(2p)(1-a²)^q. For p,q>0, differentiating its logarithm
on 0<a<1 gives a unique interior stationary point at

    a²=p/(p+q).

Its other extrema on a compact subinterval are endpoints; zero
and one are included when present. The case p=0 is monotone
decreasing on [0,1], q=0 is monotone increasing, and p=q=0
is constant one. Split an interval at zero if necessary,
evaluate the signs on each segment using parity, and then
take the union of the resulting ranges. The candidate stationary
magnitude squared is the exact rational
(p/(p+q))^p*(q/(p+q))^q. The endpoint magnitude squared likewise
uses rational powers. Outward square roots suffice. This
representation can be much sharper than independently bounding
a and sqrt(1-a²), and no angle-grid sampling or rational chart
division is required.

The remaining normalized-dot powers are monotone on each sign
side, with even powers having possible zero minimum. D's
interval and outward square root handle the last factor.
Evaluate the signed coefficient times (1) for every term and
sum directed. As in N38i, a nonnegative lower is sufficient.
This expression is continuous on the compact domain, including
boundary degeneracies. For a strictly positive P, if the
coefficient interval widths are small enough compared with the
strict margin, shrinking interval boxes gives a finite complete
cover. Uniform nonnegativity at a zero requires a separate
argument. Neither hypothesis is asserted at present.

## Not done / not checked

No conversion dictionary, coefficient counts, interval leaf
data, actual isotropic sign, or independent readout. N38i's
partial results must still receive the independent checker
before any reliance on its pass leaves. An eventual complete
N38j proof would remain confined to this fixed open spatial
corner and the actual returning ordinary Wilson ring under N38g.
It would provide neither a spatial-volume nor continuum gap.

## Resume here

First implement and independently check the exact invariant
coefficient dictionary. Only if every feature reconstructs
exactly, proceed to a frozen signed interval computation.
The next CPU cover should be registered separately from the
previous partial Cartesian cover. If the number of terms and
boxes warrants it, each independent leaf evaluation can be
batched on a GPU with a proved fixed-point endpoint and integer
overflow bound; GPU arithmetic replay does not replace the
independent-family check.

## Stage A primary conversion

The exact source at e42b31bb0 and stage-A registration at
597171271 preceded acquisition; the other-family reconstruction
checker was separately frozen by the coordinating PI before output.
The registered command

    python3 -B convert.py N38E_DIRECTORY OUTPUT_CSV

completed in less than one second on a single bounded niced desktop
CPU, exit status zero. The exact summary is:

    states 47 Cartesian terms 1838 invariant terms 349
    all exact Cartesian reconstruction checks passed

All weighted degrees, state and Cartesian keys, input digests,
candidate-span solves and final unrestricted Cartesian polynomial
equalities passed the primary checker. The complete output is
`ledger/evidence/YM-N38j/invariant-features.csv`, SHA-256
`777ab980542e324ef884b38153ac63fd4d8943e75642f0e74d461281f5ae936b`.
The 349 entries are exact rational coefficients. This is a
5.27-fold reduction in the number of raw feature terms, prior
to constructing the degree-four signed row polynomial and making
any norm or triple-square substitutions. The independent family
checker must verify all dictionary reconstructions; it need not
choose the same representation. All CPU resources were released.

Stage B has no source or data at this point. A much shorter
feature dictionary is useful preparation for that signed interval
contraction, while positivity on the full isotropic invariant
domain remains unresolved.

The separately frozen Grok-family exact reconstruction checker
completed on ARM64. Every invariant dictionary reconstructs
its corresponding frozen Cartesian polynomial; all 47 states,
all 1838 original terms, and all 349 invariant terms passed.
The complete CSV SHA-256 matches. The separate YM-N38jr
independent evidence contains the checker, source freeze,
input-interface corrections before data and result (gather
alongside this branch). Stage A's exact dictionary is
cross-family verified. The downstream signed polynomial and its
cover are a separate numerical task.
