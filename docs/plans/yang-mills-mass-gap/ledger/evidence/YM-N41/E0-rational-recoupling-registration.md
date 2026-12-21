# N41 E0: rational SU(2) spin-product recoupling primitive

This is a source freeze and bounded exact algebraic pilot;
no execution before an independent reader is frozen.
It supplies a primitive for future cap-two and cap-three
common-frame moments without the enormous total Casimir
tensor powers of the cap-one implementation.
No physical row measurement or GPU acquisition is
authorized by this registration.

## 1. Exact irreducible construction without square roots

Let V_n=Sym^n(C^2) have monomial basis indexed by i=0,...,n,
b_i=e0^(n-i)e1^i, identified with the symmetrized average
of binary tensors. Its squared basis norm is
G_n(i)=1/binom(n,i), with distinct basis vectors
orthogonal. For U in SU(2), D^n(U) is the matrix on
this unnormalized basis, acting by applying U to
every spinor. In particular its entries are the
binomial coefficient expansion

    D^n_ij(U) =
      sum_(a+b=i) binom(n-j,a) binom(j,b)
               U00^(n-j-a) U10^a U01^(j-b) U11^b.

Use a valid summation range 0<=a<=n-j, 0<=b<=j.
All matrix elements are integer-coefficient polynomials
in the fundamental entries. For a unit quaternion
(q0,q1,q2,q3), represent
U=[[q0+i q1,q2+i q3],[-q2+i q3,q0-i q1]].

For each admissible twice-spin r in |n-m|,...,n+m
with step two let k=(n+m-r)/2. A highest-weight
intertwiner vector in V_n tensor V_m is

    (X0 Y1-X1 Y0)^k X0^(n-k) Y0^(m-k).

Its entries in the product monomial basis of weight k
are (-1)^i binom(k,i) at (i,k-i).
The lowering operator is L=X1*d/dX0+Y1*d/dY0.
Let C_r map V_r into V_n tensor V_m, sending b_0
to this vector and b_(a+1) to L(C_r b_a)/(r-a).
All entries are exact rationals. The map is an
intertwiner because the highest vector is killed
by raising and the lowering normalization matches
V_r. Distinct r define orthogonal modules; with
s_r=||C_r b_0||^2 in product Gram G_n tensor G_m,
Schur gives C_r^T G_nm C_r=s_r G_r.
The dual channel map is

    B_r=(s_r G_r)^(-1) C_r^T G_nm.

Then B_r C_r'=delta_(r,r') I (rectangular zero for
different channels) and sum C_r B_r=I by dimension.
The exact product recoupling is

    D^n_ij(U) D^m_kl(U)
        = sum_(r,a,b) C_r[(i,k),a] B_r[b,(j,l)]
                                  D^r_ab(U).

For each r, a=i+k-(n+m-r)/2 and
b=j+l-(n+m-r)/2 are forced by weight conservation.
Hence at most one output matrix entry per channel r.
There is no dense 2^(n+m) tensor. The inverse oriented
matrix entry is obtained by the two-leg alternating
tensor and the unnormalized basis transpose:

    D^n(U^(-1))_ij
      = (-1)^(i+j) binom(n,i)/binom(n,j)
                                  D^n_(n-j,n-i)(U).

For a probability Haar or central convolution law,
integrating D^r_ab gives c_r delta_ab. A central
pair contraction is therefore the product recoupling
sum restricted to a=b. The same rule handles formal
central coefficient functionals.

## 2. Fixed independent matrix-moment arithmetic pilot

Primary source: su2_rational_recoupling.py. It reuses
frozen D0a Gaussian-rational helper arithmetic and
D0b's small sparse Casimir moment integrator only for
the predeclared regression checks. The new highest
vector, lowering, dual maps, and recoupling operations
do not use the Casimir matrix algorithm.

Output exact CSV columns
regime,n,i,j,m,k,l,numerator,denominator.
Order regimes haar,formal-haar. For each regime,
n=0,1,2,3; i then j from 0 to n; m=0,1,2,3;
k then l from 0 to m. Value is the bilinear
(no conjugate) central integral of D^n_ij D^m_kl,
using c_0=1, c_n=0 (n>0) in haar and
c_n=1/(n+1)^2 in formal-haar. Every value is a
reduced exact real fraction. There are 900 keys
per regime, 1800 total plus header.

The independent reader may expand symmetric matrix
entries from the binomial formula in fundamental
quaternion coordinates, then compute every central
integral by the Cartesian S^2 conditional direction
moment and scalar character fusion formulas of
common-frame-moment-registration.md section 2.
It must not reuse the new CG product coefficients,
highest vectors or dual maps. Independent reader
may also use a directly constructed Casimir projector
on total tensor degree n+m<=6 as an independent
alternative. Freeze before both runs. Require exact
agreement on every field by key.

Internal registered predictions:

- For every n,m<=3, every allowed intertwiner's
  columns have the prescribed weight support,
  squared norm s_r G_r(a), and distinct columns
  are orthogonal in G_nm (including across r).
  The total dimension equals (n+1)(m+1).
- All fundamental product recouplings for n,m<=3
  evaluate identically to the product of the actual
  symmetric-power matrices at the five quaternion
  fixtures 1,i,j,q,p, q=(1,2,2,4)/5 and
  p=(2,1,-4,2)/5.
- Repeat full embedding norm/orthogonality and
  dimension checks for larger spin pairs
  (4,4),(8,8),(12,12),(12,4). For each pair check
  at q the product entries with tuples (i,j,k,l)
  equal to (0,0,0,0),(n,n,m,m),
  (floor(n/2),floor(n/2),floor(m/2),floor(m/2)),
  (n,0,0,m),(0,n,m,0). This exercises shared
  channels through r=24 but avoids a dense table.
- For n=0,...,12 and q=i,(1,2,2,4)/5,
  (2,1,-4,2)/5, every inverse-oriented matrix
  entry matches the independently evaluated
  binomial symmetric-power matrix at q^(-1).
- For each four-entry fundamental monomial with
  total degree at most eight, compare the
  recoupled central integral obtained by repeated
  multiplication to the archived D0b small-sparse
  Casimir routine at both haar and formal-haar.
  This directly validates its replacement in the
  cap-one engine. No use of the primary product
  routine inside the old Casimir comparator.

All exact equality controls must pass. The output
is a pivot-level algebraic certificate, not a
computed cap-two physical moment. Preserve partial
or failed data with exact first discrepancy and no
retry unless separately registered.

Command: python3 -B su2_rational_recoupling.py PAIR_CSV
One niced CPU, 300-second wall limit, 512 MiB virtual
address limit. Same caps for independent reader.
Fresh resource sample and claim/release. No GPU.

## 3. Primary result

The E0 primary 56280ab03 and independent Cartesian matrix
entry reader ae83f1840 froze first. The single registered
primary run exited zero, 5569/5569 exact internal controls.
Elapsed 3.58 s, maximum resident 16628 KiB. CPU released.
The exact primary output E0-pairs-primary.csv contains all
1800 fields (44598 bytes), SHA-256
b757dc2baed0ebafdaddcc1ea50cb80f194737db80cf8b3c39594d32e39f57fa.
All large-spin, inverse-orientation and small-Casimir regression
controls passed. No physical moment, GPU, retry or source
change was made.

## 4. Independent result

Receipt 92684b287 reproduces all 1800 forward pair entries
byte-for-byte, with the same SHA-256. Its own scalar, trace,
magnetic-support and monomial controls passed. Of the 1800
entries 1578 are zero. The independent Cartesian reader
does not verify the primary's larger-label or inverse
checks, which remain explicitly internal controls. Both
CPU slots released. This is exact algebraic primitive
verification by independently implemented readers of the
same Codex family, not a cap-two physical moment result.
