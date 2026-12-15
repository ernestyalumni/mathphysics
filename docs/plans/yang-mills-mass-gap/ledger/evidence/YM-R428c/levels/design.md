# K5c3 registration. Full low spectrum of the open SU(2) cube

Use the graph and basis at K5c1 8745f2a9, the Q-space
floor at K5c2 a40214d5 and its 19 positive couplings
c=|u|. Use all 12 links and all physical states. K5c3
encloses energies in this geometry. It does not certify a
periodic or spatial continuum limit.

## Reduction and residual

Use the vacuum, all six faces and Q=K>=9. For each c
and total degree cut d in {12,16,20}, produce four scalar
Schur probes. In the following order use G (negative
vacuum root), A (positive uniform root), E (opposite
pair difference of sums), T (one opposite difference).
The unnormalized vectors w on the six faces in K5c1
order are (1,1,1,1,1,1) for G and A, (1,1,-1,-1,0,0)
for E, (1,-1,0,0,0,0) for T. Let N be their squared
lengths. The corresponding multiplicities are 1,1,2,3.

Let B=QHQ, C=QHw, gamma the E=9 floor. At z<gamma
away from the vacuum pole write

 f=6-z+delta 3c^2/(2z)-<C,(B-z)^(-1)C>/N,

with delta=1 on G and A, zero otherwise. Select a trial
Y≈(B-z)^(-1)C in the rational K5c1 basis on degree <=d.
The full residual R=C-(B-z)Y is supported on Q through
degree d+4. Use the full physical metric in every form.

 F=6-z+delta 3c^2/(2z)-(<C,Y>+<R,Y>)/N,
 error0=||R||²/(N(gamma-z)),
 error1=sum_i metric_i R_i²/(N(gamma-z+1_{degree_i>20}(K_i-33))).

Then F-error1<=f<=F. The first error is a simultaneous
weaker control. For the improved denominator subtract
1_{degree>20}(K-33) in the omitted block of K5c2,
leaving the exact same Schur penalty. This use of error1
requires a verified positive witness at E=9. If the
floor is a baseline at any c, revert to error0 for that c.

Use f'<=-1 for the interval
 [z+min(0,F-error1), z+max(0,F)].
Use its intersection with the analytic bracket [-6c,0]
for G or [1,6] for A,E,T. Require a nonempty result.
Round all final endpoints outward at precision 10^-18,
including each of the two error bounds upward. Also
report the residual norm square inside degree d and
outside degree d, each upward at precision 10^-30.
For the final comparison intersect the sound enclosures
from all three cuts before taking differences. Keep
individual cutoff tests visible.

## Trial generation and independent check

Use the symmetric floating matrix in orthonormal coordinates,
a scalar root search on [-6c,-10^-9] and [1,6], and
shifted conjugate gradient solves on Q with degree <=d.
Quantize the probe z to t/10^14 and coordinates Y to
integer y/10^18 in the rational basis. For compactness
use cube permutations and flips that fix the face vector
up to sign and signed orbit averages before rounding.
On a sign conflict set the coordinate to zero. These
choices only generate trials. Validity is determined by
the exact full residual check of the expanded vectors,
even if the trial itself is suboptimal.

For each cut save one row per coupling and sector with
c numerator a, denominator b, degree d, sector, integer
t, and compressed vector data. Expand into a dense list
of integers y over Q with degree at most d in increasing
original index order. An independent mathematical reader
uses the original canonical binary and expanded vectors
to recompute all four scalar bounds at all points by
exact rational arithmetic. Require all 228 rows to agree.
Abort on any disagreement, inconsistent intersections,
invalid range, wrong pole, or failure to include the
outgoing weighted residual. Include controls for omission
of the outgoing shell, for an incorrect sign of the pole
and for the wrong kinetic normalization. Retain an
unresolved ordering or shift as such.

Use one low-priority desktop CPU, one BLAS thread, the
registered independent reader and freshly checked host.
Use a separate design for any later thermal trace test or
trial-space comparison. Preserve a stopped run and record
repairs before replay.

## Predictions

1. All four roots lie strictly below gamma at all 19
   couplings, separated by the same analytic brackets for
   each of the three cuts. The three enclosures per energy
   intersect. The excited ordering is predicted A<T<E at
   least through 1/2. Predict the A singlet remains first
   through 2, but check every other sector.
2. Expect a positive shift above six for all tested c
   through one. The previous continuous interval covers
   only c<=0.72. Forecast an eventual turnover and a gap
   below six by c=2. No post hoc interpolation between
   these isolated c values will be used.
3. At d=20, predict absolute first-gap width below 10^-9
   at c=1/4, below 10^-5 at one and below 10^-3 at two.
   Predict every individual error1 at d=20 smaller than
   its d=12 counterpart, and a strictly positive outgoing
   residual at d=20. The excited roots should be more
   sensitive to the cut than the vacuum at c=1.
4. All primary and independent results match. Separately
   record any failed prediction even when the arithmetic
   succeeds.
