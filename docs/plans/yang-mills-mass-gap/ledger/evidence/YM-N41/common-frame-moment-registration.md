# N41 D0 prospective common-frame moment engine

This is a design, following independently verified ranks (B0)
and positive rim tails (C0). No code or numerical run is
authorized by this text alone. Freeze each primary and
independent source, execution caps, and exact input table
before acquisition. Start with a CPU exact test at rim caps
K=1,2. Retain all shared-frame fusion channels, including
those beyond K. Advance to a modular CUDA C++ contraction
only after the exact controls pass. The final K=5 route
must pay the verified C0 tail and the row-domain enclosure.
A favorable finite fixture is not a uniform row sign.

## 1. Graph and exact moments

Use one open three-face corner from N41 with reduced radial
edges 01,02,03 and length-two rim edges 12,13,23. Fix
the shared-edge frame endpoint hat_g_1=I,
hat_g_0=g, hat_g_2=n_2 g, hat_g_3=n_3 g, where g,n_2,n_3
have the central temporal density k. For rim subset S
replace the inactive p factors by one. With independent
magnetically weighted Y=(Y12,Y13,Y23), define

    H_g(x,Y) = E_(n2,n3) prod_(ij in S)
                  p_K(x_ij hat_g_i Y_ij^(-1) hat_g_j^(-1)),
    p_K(U) = sum_(n=0)^K (n+1) alpha_n^2 chi_n(U).

Keep raw unnormalized moments, using the full radial frame
law (no artificial radial cutoff). Two copies of (n2,n3)
are always independent in a two-replica moment, even when
the shared g is the same. Let m(g)=E_Y H_g. Output the
following six moments for every fixture row:

    M       = E_g m(g)
    Z       = E_g m(g)^2
    U       = E_(g,g',Y) H_g(x,Y) H_g'(x,Y)
    V       = E_(g,Y) H_g(x,Y)^(2-replica)
    U0      = E_(g,g',r,Y) H_g(x,Y) H_g'(x,rYr^(-1))
    V0      = E_(g,r,Y) H_g(x,Y) H_g(x,rYr^(-1))

Here g,g' are independent unless the same-frame expression
is indicated, and r is one independent Haar conjugation
common to the entire three-chord second replica. In Z
the two magnetic Y vectors are independent; in U,V,U0,V0
the same Y enters both replicas. Distinguish these by
separate data indices in the implementation.

The directed test in N41 uses
e_open=U/M^2-1, e_closed=U0/M^2-1, u=Z/M^2-1,
w_total=(V-U-Z+M^2)/M^2, w_invariant=(V0-U0-Z+M^2)/M^2.
Do not require a pointwise p_K positivity at nonzero K.
These are polynomial approximations and their omitted-spin
errors are charged before comparing to the true inequalities.

## 2. Primary versus independent exact representations

Primary: construct the SU(2) representation D^n in the
unnormalized symmetric-power basis of n binary spinors.
Its matrix coefficients in quaternion coordinates have
integer or Gaussian-integer coefficients. Build the
tensor-product spin projectors as polynomials of the
total Casimir with rational coefficients. In the chosen
basis the two-leg alternating tensor, binomial norms and
orientation dualities must be applied at each interface.
On a central frame the normalized integral of each
irreducible D^r is c_r(t) I, where c_r(t)=alpha_r for
temporal frames, beta_r for magnetic frames, and the
spin-zero selection for Haar r. This gives an exact
tensor contraction with rational coefficients in these
central-moment symbols. CPU prototype can use exact
rational arithmetic or modular evaluation with a signed
reconstruction bound.

Independent: expand characters as Chebyshev polynomials
of the quaternion scalar component and carry quaternion
products and inverses in Cartesian coordinates. Do not
reuse the primary spin projector or its tensor
contraction. Integrate polynomials in one quaternion
under central law via independent moment formulas.
For monomial q0^a q1^b q2^c q3^d, an odd vector exponent
gives zero. For even exponents (2b',2c',2d') put
P=b'+c'+d'. The direction moment on S^2 is

    A = (2b'-1)!! (2c'-1)!! (2d'-1)!!
                      / prod_(j=0)^(P-1) (3+2j).

The remaining scalar polynomial is
A q0^a (1-q0^2)^P. Expand by binomial coefficients.
For a power q0^h, using q0=chi_1/2,

    integral q0^h central(dq)
      = 2^(-h) sum_(n=0,...,h; n=h mod 2)
         [binom(h,(h-n)/2)-binom(h,(h-n)/2-1)]
                  (n+1) c_n.

Out-of-range binomial coefficients are zero. This is
an independent rational evaluation of central moments:
Haar corresponds to c_0=1 and c_n=0 for n>0.
The recurrence for the integer multiplicities follows
from repeated fusion by chi_1. Alternatively, exact
Haar moments combined with the positively summed
exp weight can independently enclose the physical
Bessel-specialized moments, without a symbolic
Casimir table.

## 3. Fixed exact fixtures and pass criteria

Use both K=1 and K=2, with path subset S chosen from
empty, {12}, {12,13} and {12,13,23}. Use the following
ordered input configurations (unit quaternions in
coordinates 1,i,j,k), inactive chords set to identity.

- Flat (1,1,1), central flipped (-1,1,1),
  mixed center (1,-1,-1).
- Collinear (i,i,1), crossed (i,j,1).
- Orthogonal (i,j,k), and
  rational ((1,2,2,4)/5,(2,1,-4,2)/5,(2,-4,2,1)/5).
- For each noncentral fixture an exactly gauge-equivalent
  second row obtained by simultaneous conjugation of
  all active x by i, and a row with the two active
  detours interchanged (when S is {12,13}).

In the first algebraic pilot evaluate all six unnormalized
moments as exact rationals. The coefficient regimes are
(i) Haar temporal and magnetic, alpha_0=beta_0=1 and
all higher coefficients zero, (ii) formal temporal
alpha_n=1/(n+1)^2 and Haar magnetic, (iii) the same
formal temporal with formal beta_n=1/(2n+1) (both
normalized at n=0). These two formal nonzero coefficient
assignments are algebraic contraction fixtures, not
asserted probability measures or physical couplings.
The independent code must generate every moment for
the same key set independently. Record exact agreement
on every one, including nontrivial signs. No arithmetic
rounding or approximate agreement is permitted in
this pilot. A later directed physical coefficient run
can select beta_t=beta_s=11949/5000 with the C0
factored 48-term positive Bessel intervals and rigorous
geometric tails; freeze that registration separately.
All coefficient indices needed in a pilot follow
from section 4 below; never truncate intermediate
spin indices at K.

Mandatory analytic controls:

- Empty S or Haar temporal alpha_n=0 for n>0 gives all
  six moments exactly one, regardless of x and beta.
- Haar magnetic beta_n=0 for n>0 gives M=Z=1 for all x
  because each fixed-frame p_K integrates to one
  under Haar.
- In the one-rim S={12} Haar-magnetic fixture, the
  four second moments are exactly

      U  = sum_(n<=K) d_n^2 alpha_n^8,
      V  = sum_(n<=K) d_n^2 alpha_n^6,
      U0 = sum_(n<=K) alpha_n^8 chi_n(x12)^2,
      V0 = sum_(n<=K) alpha_n^6
                   sum_(r=0,2,...,2n) alpha_r chi_r(x12).

  These follow by the one nonshared-frame integral,
  translated-character Haar orthogonality, followed
  by class averaging in the rotated moments. At flat
  x12=I, V0 uses chi_r(I)=d_r. Check general noncentral
  fixtures too.

- In the two-face S={12,13}, K=1, Haar magnetic fixture,
  the independent-frame, conjugation-projected second
  moment U0 at flat x is

      1 + 8 alpha_1^8 + 4 alpha_1^12
                  + 12 alpha_1^12 alpha_2^2.

  This is the complete theta spin basis under the rim
  cutoff: the (a,b)=(1,1) sector permits shared
  J=0 and J=2, even when K=1. A deliberate mutation
  deleting shared J=2 removes the last positive term
  and fails this check.
- In the same two-face K=1 Haar-magnetic fixture, the
  U0 difference between input (i,i,1) and (i,j,1) is

      4 alpha_1^12 + (4/3) alpha_1^12 alpha_2^2.

  Both single-face traces vanish in these fixtures.
  The difference is exactly the relative-frame
  rectangle sector specified by N41. Independently
  closing each face algebra would erase it.
- At K=2 in the two-face Haar-magnetic fixture,
  compare U0 against the complete theta sum
  sum_(a,b<=K,J triangle) alpha_a^6 alpha_J^2 alpha_b^6
                          |phi_(a,J,b)(x)|^2,
  with J allowed up to 2K, in every fixture row.
- Simultaneous conjugation of all active inputs
  preserves each of the six moments for central
  frame laws, even the formal central coefficients.
  Interchanging detours in the two-face subset
  preserves the moments. A separate-y-rotation
  mutation in U0,V0 may erase relative modes and
  must not be accepted merely because scalar
  one-rim tests pass.

The two-face controls and expected identities are exact
statements, not numerical predictions for the full
three-face moment size. Unresolved or disagreement
must be archived. Do not silently replace a contraction
after seeing data.

## 4. CUDA C++ cap-five implementation plan

The exact fixture pilot must establish both Haar
normalization and the linked relative-frame contribution
before GPU work. Retain a sparse contraction graph rather
than a dense physical Gram:

- A rim factor (n,m) between two replicas uses n,m<=K
  and its weighted output integral sums intermediate
  r from |n-m| to n+m in steps of two. It carries the
  full spin matrix indices at its frame endpoints.
- Each nonshared frame has degree <=2K per replica;
  the shared g has degree <=4K per single corner
  replica, <=8K in a same-frame two-replica corner
  moment or when two corners join in one replica.
  The common Haar rotation r in U0,V0 acts by
  conjugation on all three Y variables of the second
  replica, and its degree is <=6K. One Y chord has
  degree <=2K; each fixed x chord also has degree
  <=2K. Integrate all allowed intermediate spins up
  to these degree bounds. In particular the cap applies
  to the original rim labels only.
- For the single-corner moment, contract the three
  rim tensors through n2,n3 for each replica. Sum
  into a tensor with open shared g or (g,g') indices;
  retain r as common in rotated moments, including
  for the same-g join. Evaluate ordered sums over
  allowed spin channels and magnetic indices; hoist
  common single-link Casimir/projector coefficients
  out of fixture loops. The two-corner direct moment
  joins these tensors at the *same* frame indices
  and uses the same r when rotating the second
  replica in both corners. Then integrate those
  common remaining frames. Do not multiply separately
  averaged closed corner matrices.
- For exact rationals, choose a basis where all
  Clebsch--Gordan contractions, trace factors and
  monomial moments have rational coefficients. A
  fixed common denominator per contraction stage
  may be cleared by integer multiplication. Use
  modular GPU arrays indexed by prime, fixture,
  moment, and contraction channel, with deterministic
  non-overlapping output reductions. Each modular
  prime must avoid every cleared denominator.
  Build an a priori upper bound B for the absolute
  integer numerator from the sum of absolute products
  of local tensor coefficients. Unique signed CRT
  reconstruction requires product of primes >2B.
  Freeze the prime list and bound before any run.
  Cross-check selected or all cap-1/2 rows on an
  independent rational CPU implementation.
- At cap five the verified single-corner row error
  is below .000008969 and each unnormalized
  two-replica moment error below .000072745. Retain
  all six unnormalized moments and the exact signed
  subtractions of section 1. The magnetic denominator
  must be enclosed before any ratio decision.
  Use a directed uniform input-row cover in the
  three-chord invariant chart for the single-corner
  criteria. The prospective complete two-corner
  sign can instead use the exact joined moment of
  N41 (11), with one retained common rotation.
  No sign conclusion follows from the fixture
  calculations or from the regulator bound alone.

The CPU pilot and the GPU production wave are separate
registrations. Fix source hashes, exact output schema,
resource caps, immutable input tables, prime list and
CRT bound for modular runs, and the independent source
before executing either. GPUs will only be requested
if the verified CPU pilot and exact tensor sizes make
the larger calculation useful.
