# N41 D0d independent rational coefficient solve

The three independently frozen spin extraction batches
have sealed all 594 raw values, with no partial rows
or failures. After exact agreement with the 594 Cartesian
raw fields and PI authorization, solve the interpolation
system independently. Do not read the Cartesian
coefficient output until the new exact solve seals.
This is coefficient recovery, not a signed chart cover.

## Inputs (exact SHA-256)

- basis.csv
  3e42e553b514b01f7d8e82f5cb8f11c10f9f681afed75f872e31bef43a115c3c
  header column,a1,a2,a3,p,q,r,omega.
- matrix.csv
  f0870cc52b099f33dd0ed9c3da0be692969c5fd1eba1d9374bb8e8387abb2a70
  header row_id,c000,...,c098.
- combined spin-all-99.csv
  c795a885238ae02ad47e913808ecec318ea1ea1d46da1e0311150739027da154
  header row_id,moment,numerator,denominator.
- sealed D0c-primary.csv
  4fb87f758c7643d817e7524409d33a5882e9d3e1913bed38870df4e6270dddc7
  prior exact full-rim fixture reference, not solve input.

The selected 99-point rank replay passed independently
at 40713386c. The spin evaluator f01dc3d85 used
the locked points SHA and the same rational lower
grid coefficient table as D0c. All six raw moments
per point refer to the complete physical cap-one
three-rim regulator.

## Independent exact rational solve

The Cartesian coefficient solver uses fraction-free
integer Bareiss after row/RHS denominator clearing.
This independent code uses direct exact rational
Gaussian elimination with row pivots, carrying
the six RHS vectors through row operations.
At each column select the first nonzero pivot
among remaining rows, exchange rows if needed,
eliminate lower entries, then back substitute
over the rational field. A zero pivot is a
failure. No modular arithmetic, denominator
clearing, or code reuse from the Cartesian solver.

The exact output header is
column,a1,a2,a3,p,q,r,omega,moment,numerator,denominator.
Use the 99 basis columns in order, then moment
M,Z,U,V,U0,V0. Expect 594 exact coefficient fields
plus header. Each output fraction is reduced.
Compare to the separately solved Cartesian
coefficient file only after both seal.

Registered controls:

- All 594 residuals agree exactly with the original,
  immutable interpolation matrix and spin RHS.
- The M polynomial has zeros in all 84 basis columns
  whose multidegree exceeds one on any chord. For
  exponents (a1,a2,a3,p,q,r,omega), the respective
  degrees are a1+p+q+omega, a2+p+r+omega,
  a3+q+r+omega.
- All 42 moment fields from the seven complete
  three-rim D0c physical fixtures are exactly
  recovered by evaluating the extracted invariant
  polynomial in their scalar components, vector
  pair dots and signed triple product. This is
  a held-out reference comparison and does not
  recalculate new physical spin rows.
- At the same D0c lower-grid coefficients c1,c2,
  M(i,j,k)-M(i,j,-k) equals the exact positive
  symbolic control
  2*(4*c1^2)^3*c1^3*eta^2*(1+2*c2),
  eta=(1-c2)/4, predeclared by the D0d paper.
  This detects the missing signed orientation
  sector by evaluating the recovered polynomial.
- All 594 coefficient fields agree exactly with
  the independent Cartesian solve.

The new solver does not compute any additional direct
moment values, nor a uniform chart inequality. The
raw coefficient rounding allowance from D0c applies
to every recovered polynomial because the exact
invariant basis premise and rank witness establish
unique interpolation. The paper proof of that basis
is a separate review obligation.

Command:
python3 -B d0d_spin_solve.py BASIS MATRIX SPIN_ALL D0C_RAW OUTPUT
One niced CPU, 300 s wall, 512 MiB virtual memory
cap, fresh sample and claim/release. Preserve any
partial coefficient file, failing residual, or runtime
stop. No retry without separate registration. No GPU.

## Primary independent spin solve result

All 594 raw spin and Cartesian fields were compared
exactly and agreed byte-for-byte by the PI before
authorizing this solve. The frozen source 3cbf83f85
ran once, exit zero, 2.57 seconds, maximum RSS 18592 KiB,
with 63 row-pivot exchanges. All 594 original matrix
residuals, the 84 required mean-degree zeros,
42 held-out D0c fields, and the exact symbolic
orientation contrast passed. The sealed coefficient
table contains the complete 594 fields, 372239 bytes,
SHA-256

    22fb865898ed7ff048330f9d6e633f2164d839ace9f491a9885dc09f9ebeaa53

Its exact original remains in the private evidence
archive. CPU released. Independent Cartesian coefficient
comparison pending. No signed uniform chart enclosure
or newly evaluated physical row is part of this solve.

## Joint exact result

The executing PI ran the independently frozen Cartesian
Bareiss solver locally, after both raw tables sealed and
all 594 input fields agreed. It reports all 594 residuals,
84 mean zeros, 42 prior fixture fields, 18 direct held-out
fields and orientation control passed. The full Cartesian
and spin coefficient files compare byte-for-byte, with
the same exact SHA-256
22fb865898ed7ff048330f9d6e633f2164d839ace9f491a9885dc09f9ebeaa53.
The two contraction implementations and two exact solve
algorithms are independent implementations of the same
Codex family. The reconstructed uniform invariant
polynomials now have matching algebraic coefficients
under the reviewed basis/rank premise. A separately
registered signed-range cover remains necessary for any
uniform cap-one comparison. No all-spin or continuum
conclusion follows from extraction.
