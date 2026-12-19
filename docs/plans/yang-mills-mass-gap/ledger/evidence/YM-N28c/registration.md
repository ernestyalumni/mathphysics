# N28c registration — multiple conditional excitation weights

Freeze before access to the absolute amplitudes. N28c is a separate
secondary matrix-inertia comparison to N28. Use the identical
registered streams, hashes, group statistics, entry intervals, smearing
directions, times, multipliers and seed hypotheses as N28
(647c7b906). Preserve N28 and N28b unchanged. The N28c paper
derives the orbit factors and exact inertia test.

For each point, d in {1/45,1/80} and k in {0,3,6,10}:

1. Repeat the frozen N28 scalar candidate search to obtain the
   first-state grid lower value for every class, with all its
   gates. Use the original N28 allowances, without iterative
   tightening.
2. For each class compute the integer factor f before inspecting
   its amplitudes. G0 and E0 use f=1. P uses f=1 if both
   transverse coordinates belong to {0,L/2} and f=2 otherwise.
   For nonrest G enumerate the actual signed-permutation orbit
   of that folded momentum in (Z/L)^3; quotient by sorting positive
   coordinates and simultaneous inversion as in the paper. The
   number of representatives b multiplies a=1 for entirely
   self-conjugate momentum and a=2 otherwise. Thus f=ab.
   Independently verify the orbit multiplicity against the original
   N28 class count.
3. Construct exact entry intervals for C(t), subtracting the GB
   interval product at G0. Take entry midpoints and half widths,
   then the row-radius Loewner bounds L(t),U(t) of the paper. For
   t=0,..,3 verify nonnegative inertia of U(t), and compute H
   with nuisance 4 Delta. If U is not PSD, flag the delay
   incompatible and omit it. If H(1,t) has positive inertia,
   flag the delay incompatible and omit it. If any such
   incompatibility or the original N28 scalar incompatibility
   occurs at k=6, label this N28c point/d result unresolved.
   Other multipliers omit affected tests as in N28.
4. For j=1,...,1+floor(3/f) use the exact grid bisection for
   positive inertia at least 1+f(j-1). If the predicate is false
   at zero assign zero. Otherwise take the largest passing
   grid point. For each j take the maximum over the four delays
   (earliest delay on a tie). For j=1 also retain the scalar
   grid value if it is at least the matrix value, preserving the
   original direction on a tie. Use zeros for absent ranks.
   Verify the final grid list is nonincreasing in j.
5. Raise each grid value to n, repeat with the independent N28
   multiplicity and sum the weights and their squares. Use the
   original N28 strict comparisons to g-star and U_d (no
   new threshold). Only the original simultaneous interval
   event and seed hypothesis are assumed. Report rational sums,
   status, factor and number of representatives for every class,
   all selected ranks and delays, the scalar first-state weight,
   and the difference from the scalar-only result. Retain both
   original and matrix gate records.

## Controls and predictions

- Exact legal-seed and above-seed diagonal fixtures on four real
  rest-state operators. Use n=6,T=24 and transfer spectra
  {1,2/5,7/20,3/10,1/4} and {1,2/5,2/5,2/5,3/10}, respectively.
  Each observable is the real unit swap with one of the states
  and otherwise zero. Use exact period normalization and the G0
  allowance. The legal fixture must certify no weight above its
  ordered actual spectrum and fail to exclude 1/45. The above-seed
  fixture must exclude 1/45 by the matrix sum whereas its largest
  single state cannot exceed g-star.
- Complex-real rank control. A single representative of a
  non-self-conjugate momentum pair has one complex overlap vector
  (1,i,0,0) at single-step eigenvalue 2/5 (the opposite momentum
  has the conjugate state). Its real overlap matrix has rank two.
  The f=2 factor must count at most one state per momentum.
  Also construct an averaged rank-four positive matrix from
  two independent rank-two representatives with one state per
  representative, and check that factor f=4 still counts at
  most one state per momentum.
- Enumerate G class quotient counts independently for all folded
  momenta at L=12,14,16,18,20 and verify the total signed orbit
  sizes. In particular the generic folded tuple (1,2,3) must
  have 48 actual momenta, four representatives and f=8.
  All self-conjugate cases give f=1.
- Test exact inertia of both a nonzero-diagonal rational Schur
  pivot and an all-zero-diagonal off-diagonal pivot, and test
  the row-radius Loewner enclosure on rational endpoint examples.
- Test the existing excited-only null signal on a one-entry
  matrix and the original N28 scalar controls. It must certify
  no positive vacuum weight.
- Prediction from the method only: subject to its integrity
  gates every N28c ordered first-state weight is at least its
  original N28 scalar counterpart. The aggregate lower sum
  cannot decrease, and extra ranks may remain zero if not
  resolved. No claim about which archived point excludes is
  made. A gate failure remains visible, even if an input
  scalar result excluded.

No new sampling, policy change, selection of a fitted mass, or
hosted call enters this registration. One low-priority CPU is
sufficient. Freeze the independent family reader and obtain
cross-family proof review before relying on the result.
