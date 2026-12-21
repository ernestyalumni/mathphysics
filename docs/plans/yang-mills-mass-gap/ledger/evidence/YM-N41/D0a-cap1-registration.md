# N41 D0a: exact cap-one common-frame moment pilot

Scope: N41 common-frame-moment-registration.md sections 1--3,
narrowed to cap K=1 and empty, one-rim and two-rim subsets
with active rims drawn only from {12,13}. No rim 23,
cap two, physical magnetic row sign, or GPU acquisition.
Primary: common_frame_cap1.py. Separate reader required
before acquisition. This registration and source will
be frozen prior to any primary or independent run.

## 1. Spin-tensor reduction and computational bound

Since rims 12 and 13 meet the endpoint with fixed frame
hat_g_1=I, each active rim uses its own independent
nonshared frame n_i. At cap one the rim character
density is p_1(U)=1+2 alpha_1^2 chi_1(U).
For either active chord the integral over its own
nonshared central n_i exactly gives

    H_g(x,Y) = product_(active i) [1+h chi_1(g^(-1) x_i Y_i^(-1))],
    h=2 alpha_1^3.

The cyclic trace identity and central normalized
integral alpha_1 I supply the extra alpha_1. This
reduction is exact for the chosen subsets; it does
not apply to rim 23 shared by n2 and n3.

For one output chord, write A=g^(-1) X and
B=g'^(-1) X for the unrotated replica, or
B=r^(-1) g'^(-1) X r for the rotated one. Replace
g' by g for same-frame moments. The central weighted
one-replica and two-replica integrations give

    mean(A) = 1+h beta_1 chi_1(A),
    pair(A,B) = 1+h beta_1 (chi_1(A)+chi_1(B))
      +h^2 [ beta_2 chi_1(A) chi_1(B)
                    +(1-beta_2) chi_1(A B^(-1))/2 ].

Here beta_n are the spatial central coefficients.
The pair identity follows by integrating D^1(Y)^(-1)
tensor D^1(Y)^(-1) using beta_0 P0 + beta_2 P2,
with P0 the antisymmetric singlet projector and
P2=I-P0. We use beta_0=1. The identity
Tr[P0(A tensor B)]=chi_1(A B^(-1))/2 follows
from the determinant-one trace relation.
The two-rim moment multiplies the two pair factors
before any shared g,g',r integrations. For Z use the
square of the product of two mean factors, since
the replica outputs are independent. For U,V use
the same output Y, and use the same rotated r across
both active chords for U0,V0.

Primary represents each g, g', r in the fundamental
two-dimensional spin space. Polynomials use the
four matrix entries of each—not Cartesian moments.
The determinant-one adjugate gives the inverse
and does not introduce division by the variable.
Products of p matrix entries are moments of
the tensor power (C^2)^(tensor p); in the basis
of binary spin slots the total Casimir is

    C_p = p(4-p) I + 4 sum_(i<j) Swap_ij.

This follows from summing Pauli matrices on tensor
slots and using sum_a sigma_a tensor sigma_a
=2 Swap-I. Its possible spin eigenvalues are
n(n+2), n=p,p-2,...,0 or 1. Lagrange interpolation
in C_p gives the projector P_n onto every copy of
the spin n/2 isotypic subspace, hence a central
matrix moment is the corresponding entry of
sum_n c_n P_n. Each g or g' has degree at most
two per replica for these two active rims, or
four if both replicas share a frame. Each r has
degree at most four. Thus the largest Casimir
matrix has dimension 2^4=16. All projectors and
their entries use exact rationals, with
Gaussian-rational coefficients for the fixed
input spin matrices. This is a bounded
spin-tensor pilot with no large physical Gram
or uncontrolled interface cutoff.

Independent implementation should use Cartesian
quaternion multiplication and the central
S^2-direction/character moment formula of the
prospective registration, integrating all
shared variables separately as indicated.
The exact simplification integrating the
nonshared radial n_i can be used by both
readers, but the matrix-entry Casimir projectors
and polynomial primary source must not be reused
in the Cartesian implementation.

## 2. Immutable fixture table and schema

Output CSV columns
K,regime,subset,fixture,moment,numerator,denominator.
Every exact rational is reduced. Enumerate the
regimes in this order: haar,formal-haar,formal-formal.
In regime haar all nonzero temporal and magnetic
coefficients vanish. In formal-haar temporal
alpha_n=1/(n+1)^2, magnetic beta_n=0 for n>0.
In formal-formal use the same temporal alpha_n and
beta_n=1/(2n+1). Both n=0 coefficients are one.
The common rotation r always uses Haar.
Formal values are algebraic fixtures only.

Use the following exact fixture table in order.
Here p=(2,1,-4,2)/5 and q=(1,2,2,4)/5 in quaternion
coordinates (1,i,j,k). Superscript c means conjugation
by i (flip vector j,k signs). No other rows.

| subset | fixture | active x12,x13 |
|---|---|---|
| empty | flat | none |
| 12 | flat | 1 |
| 12 | center-flip | -1 |
| 12 | collinear | i |
| 12 | rational | q |
| 12 | rational-conj | q^c |
| 12-13 | flat | 1,1 |
| 12-13 | center-flip | -1,1 |
| 12-13 | mixed-center | 1,-1 |
| 12-13 | collinear | i,i |
| 12-13 | crossed | i,j |
| 12-13 | crossed-conj | i,-j |
| 12-13 | crossed-swap | j,i |
| 12-13 | rational | q,p |
| 12-13 | rational-conj | q^c,p^c |
| 12-13 | rational-swap | p,q |

For each regime and fixture write moments in order
M,Z,U,V,U0,V0 as defined in the prospective
registration. Thus there are 16*3*6=288 exact output
rows excluding the header. The primary produces
a single new CSV and reports its internal analytic
control count, with nonzero exit on any failure.
The independent reader should generate precisely
the same key set and rational values without the
primary output as an input. Every field must agree.

## 3. Predicted checks and limits

The earlier prospective algebraic controls specialize
as follows, all exact:

- All six moments equal one in regime haar or subset
  empty. Under Haar magnetic M=Z=1.
- For one active rim and Haar magnetic,
  U=1+4 alpha_1^8, V=1+4 alpha_1^6,
  U0=1+alpha_1^8 chi_1(x)^2,
  V0=1+alpha_1^6(1+alpha_2 chi_2(x)).
- In the formal-haar two-rim flat row, U0 equals
  1+8 alpha_1^8+4 alpha_1^12+12 alpha_1^12 alpha_2^2.
  Omitting the last term (mutation of shared J=2)
  must give a strict discrepancy.
- In the same regime the difference of U0 between
  collinear and crossed equals
  4 alpha_1^12+(4/3) alpha_1^12 alpha_2^2.
- Every simultaneous conjugation or detour interchange
  pair in the fixture table preserves all six moments;
  in particular center-flip=mixed-center in the
  two-rim subset.
- Every integrated moment is real.

Any algebraic or independent discrepancy is preserved,
with exact keyed output where available; do not correct
after acquisition or retry without separately registered
source changes. All checks are predictions, with no
claim of pass until the run.

Command: python3 -B common_frame_cap1.py OUTPUT_CSV
One niced CPU, 300-second wall, 512 MiB virtual-address
cap; fresh machine sample and claim/release before and
after. The independent CPU run uses the same caps.
No GPU or hosted calls. Preserve partial output on a
timeout. Primary and independent source hashes,
predictions and input keys must be fixed in advance.
No cap extension or rim-23 test follows automatically
from passing this pilot.

## 4. Primary result

The primary db0d46083 and independent Cartesian reader
556b32336 froze before acquisition. The single registered
CPU execution completed with exit zero and 111/111 internal
analytic controls passed. The primary output D0a-primary.csv
contains all 288 exact rational fields (11579 bytes),
SHA-256 76eb5b39c811e3bb48e03cca63386a1ad22d6c79184cc0bb5cc4dc373e23c2d2.
No retry or parameter change. One CPU released; no GPU.
Independent comparison of the sealed exact tables is
pending at this checkpoint. The data are cap-one
algebraic/formal moment fixtures on one- and two-rim
subsets, not physical isotropic moment values.

## 5. Independent result

Independent Cartesian result 88a6da436 reproduced all
288 fields byte-for-byte. Its additional separate-rotation
mutation assertion first predicted the incorrect zero
contrast; that failure was preserved. A correction-only
freeze 0f77aecd7 and independent rerun passed with
identical CSV. The actual mutated contrast is nonzero
and differs from the unmutated shared-rotation contrast.
Both CPU slots released. No physical isotropic input or
full three-rim contraction was tested in D0a.
