# N41 D0b exact cap-one complete three-rim moment pilot

The D0a exact spin-matrix and Cartesian tables matched
all 288 fields (independent receipt 88a6da436, including
the preserved extra separate-rotation assertion failure).
This separately registered stage adds rim 23, keeping
cap K=1 and the same three formal/Haar regimes. It
does not evaluate physical isotropic Bessel coefficients
or acquire GPU resources. Source common_frame_three_rim_cap1.py
reuses the unchanged generic exact matrix-entry
polynomial primitives and fixtures of common_frame_cap1.py
(db0d46083). The staged frame contraction and sparse
Casimir integration are new. No run before independent
source freeze.

## 1. Staged group contraction

Write the normalized cap-one rim factors as

    P12 = p_1(x12 Y12^(-1) g^(-1) n2^(-1)),
    P13 = p_1(x13 Y13^(-1) g^(-1) n3^(-1)),
    P23 = p_1(x23 n2 g Y23^(-1) g^(-1) n3^(-1)),
    p_1(U)=1+2 alpha_1^2 chi_1(U).

Inactive rim 23 is replaced by one in the two-rim
regression fixtures. Expand only fundamental matrix
entries of g,n2,n3,Y12,Y13,Y23. Multiply P12 and P23,
integrate n2 against its central law, then multiply P13
and integrate n3. Each nonshared frame occurs in
exactly two rim factors, so its integration requires
degree at most two. The resulting H_g has degree
at most one in the four matrix entries of each output
Y and degree at most four in the four entries of g.
It can be represented by a coefficient table

    H_g(x,Y) = sum_(a=(a12,a13,a23)) h_a(g;x)
                   E_a(Y),

where each feature index a_ij in {0,1,2,3,4} denotes
constant one or one of the four matrix entries of Y_ij
in row-major order, and E_a is the product of the three
features. Thus the basis contains at most 125 formal
multilinear products and each h_a has up to 70 formal
monomials in g through degree four. It is unnecessary
to form a dense spin-network Gram in the full
double-corner physical basis.

Build the magnetic unnormalized bilinear Gram of the
formal output basis (no complex conjugate, since H
itself is real) by the product of three one-chord
5-by-5 matrices. Each one-chord entry is the central
integral of zero, one, or two fundamental matrix entries.
Let W_ab be the factored output Gram and m_a the
constant-feature column. Then all moments are obtained
from exact contractions:

    m(g)=sum_a h_a(g) m_a,
    M=E_g m(g), Z=E_g m(g)^2,
    U=sum_ab W_ab (E_g h_a(g))(E_g h_b(g)),
    V=sum_ab W_ab E_g(h_a(g) h_b(g)).

For U0,V0 replace the second feature coefficient
table by the full common-conjugation projection on
the Y basis. Explicitly map each fundamental entry
by (r Y r^(-1))_ij=sum_ab r_ia Y_ab (adj r)_bj;
multiply through all active chord features before
integrating the same Haar r. Its degree is at most
six. The same-shared-frame g pairing in Z,V,V0 has
degree at most eight. Independent g,g' in U,U0 each
have degree at most four.

Central group integrations use the total-spin Casimir
C_p=p(4-p)I+4 sum Swap, as in D0a. Its Lagrange
projector columns preserve total magnetic weight.
At p<=8, the largest invariant Hamming-weight block
has dimension binom(8,4)=70. Use sparse exact rational
column application of each shifted Casimir factor
rather than densely multiplying 256-by-256 total
tensor matrices. Cache columns and monomial moments.
This retains all symmetric-power isotypic sectors,
including every allowable spin above the cap-one rim
label. The calculation has no pointwise normalization
of truncated kernels.

An independent reader can use a separately derived
quaternion reduction for all three rims (such as
analytic integration of the nonshared frames using
their vector moments), together with Cartesian
magnetic moments and common Haar rotation integration.
It must not reuse the primary sparse Casimir integration
or its full three-rim H_g coefficient computation.

## 2. Fixture table and exact schema

Output schema and row order:
K,regime,subset,fixture,moment,numerator,denominator.
K=1. Regimes in order haar,formal-haar,formal-formal
with the D0a coefficients: alpha_n=1/(n+1)^2 in the
two formal regimes, beta_n=0 for n>0 in Haar magnetic
and beta_n=1/(2n+1) in formal-formal; alpha0=beta0=1.
In regime haar all nonzero alpha and beta vanish.
The rotation r is always Haar. Formal coefficients
are exact algebraic fixtures, not claims about positive
measures or the isotropic coupling.

Define q=(1,2,2,4)/5, p=(2,1,-4,2)/5,
v=(2,-4,2,1)/5 in quaternion coordinates (1,i,j,k).
Superscript c means simultaneous conjugation by i.
Use the exact listed rows, in order, for each regime:

| subset | fixture | x12,x13,x23 |
|---|---|---|
| 12-13 | flat | 1,1,inactive |
| 12-13 | crossed | i,j,inactive |
| 12-13 | rational | q,p,inactive |
| 12-13-23 | flat | 1,1,1 |
| 12-13-23 | center-flip | -1,1,1 |
| 12-13-23 | collinear | i,i,1 |
| 12-13-23 | orthogonal | i,j,k |
| 12-13-23 | rational | q,p,v |
| 12-13-23 | rational-conj | q^c,p^c,v^c |
| 12-13-23 | rational-swap | p,q,v^(-1) |

All six moments in order M,Z,U,V,U0,V0.
The swapped full row exchanges nonshared sites 2 and 3
and reverses the rim 23 orientation, preserving the
central frame and Y measures. Output contains exactly
3*10*6=180 rows excluding header, each a reduced rational.
Independent reader generates identical keys and rationals
without reading the primary output. Require equality at
every key.

## 3. Registered predictions

- All outputs are real.
- All six moments equal one for Haar temporal coefficients.
- M=Z=1 under Haar magnetic for every fixture, because
  every p_1 integrates to one in the output coordinate
  for fixed frames.
- Under every regime, the full rational, rational-conj
  and rational-swap rows have identical six moments.
- All 54 two-rim regression fields match the sealed
  D0a-primary.csv by exact key and rational value.
- The 126 full-three-rim fields (seven fixtures in three
  regimes) match the separate independent reader exactly.

These are mathematical predictions before acquisition.
No predicted physical row sign or relative size is asserted.
A mismatch, timeout, or source failure is a valid result
and must be preserved before any separately registered repair.
The primary internal checks cover the reality,
normalization and paired fixture invariances; the exact
D0a comparison is against its existing sealed table,
after the new run. No pre-run execution.

Command: python3 -B common_frame_three_rim_cap1.py OUTPUT_CSV
One niced CPU, 300-second wall limit, 512 MiB virtual
address limit. Same caps for independent CPU.
Fresh ym-mon sample and private machine claim/release
before and after each execution. Preserve partial output
and logs on timeout. No GPU, no cap extension, no
physical coefficient run. This does not authorize
any cap-five production acquisition.

## 4. Primary result

The registered primary 26da06300 executed once after the
independent full-three-rim Cartesian source froze at
fb23e133a. Exit zero under the CPU resource limits:
elapsed 5.83 seconds, maximum resident set 21404 KiB.
All 36 internal controls passed. The sealed
D0b-primary.csv has all 180 exact fields, 8725 bytes,
SHA-256 e1f06008958533b9a5600ab71370b386215353562aeea6ed3cb9e09e004a5513.
Post-acquisition comparison by exact reduced fractions
and key against the archived D0a-primary.csv passed
54/54 two-rim fields. No primary parameter change or
retry and no GPU. CPU released. The independent
full-three-rim replay is pending.

## 5. Independent result

The separately frozen complete three-rim Cartesian source
fb23e133a reproduced every one of the 180 exact raw fields
byte-for-byte (receipt 25e3ad436). The independent full
288-key D0a replay also matched, as did the 54 regression
fields. Its runtime was 4.24 seconds with maximum resident
19188 KiB. No failure or repair. Both CPU slots released.
The arithmetic readers are independent implementations of
the same Codex family. This concludes the formal algebraic
fixture stage, without physical coefficient specialization.
