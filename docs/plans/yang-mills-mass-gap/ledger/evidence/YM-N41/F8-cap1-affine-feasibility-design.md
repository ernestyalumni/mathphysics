# F8 bounded cap-one invariant Gram feasibility design

Prospective planning only. This registration proposes a separate optional
known-target calculation after the cap-two route's priorities. No
numerical solver or physical moment table is read for this design.
It requires a future primary and independent-verifier source freeze,
the exact input seals, and PI dispatch. It does not authorize any
cap-two calculation.

## Exact sizes and target assembly

Use the verified cap-one F7 ordered center-product map: 99 logical
output keys and 731 ordered columns. Apply the exact ordinary-color
sign (-1)^R from the F8 conjugation audit and add the two ordered
columns for each off-diagonal symmetric unknown. This gives
388 real symmetric entries in blocks (15,21,8,1), covering the full
invariant degree PSD class. Check map symmetry by-entries, every
center conjugation sign and complete map provenance before use.
Verify the 99 Fourier rows including logical zeros.

Assemble the seven registered F5r/F5d directed lower targets using
exact same error budget:
closed (3/100,U0), open (1/25,U), u (3/50,Z), w0 (1/40,U0),
w (11/50,U), negative_w (1/10,U), negative_u (1/20,Z).
Read only their already sealed cap-one reduced moments, and form
the exact squared linear mean and constant terms in R=0. Cross-check
the full complex invariant Fourier vector against the independently
reconstructed F2/F5r directed polynomial, including orientation-odd
terms, if using that as the primary target rather than the independent
verifier's route. For these seven targets require exact real
coefficient arrays and verify all coefficient rows.

Compute exact rational Haar Gram G_R of the center functions from
the F4 inverse and original orthogonal raw norms 1/d_n. Verify SPD
by rational congruence and compute exact row-sum norm of its inverse.
Let p0 denote the constant Fourier coefficient. If p0<0, or p0=0
and p nonzero, the exact integral excludes PSD. If p0=0 and p=0,
record a trivial zero-polynomial result separately. Otherwise use
the finite PSD entry bound of F8 audit (5) to scale Q_R=B_R H_R.
Bounds -1<=H entries<=1 contain every PSD solution. Compute the
exact scaled affine map rank, pivot rows/columns via fixed
lexicographic rational elimination, and exact left consistency.
No rank value is predicted. A putative inconsistency must be
reported with a checkable exact certificate, not a floating residual.

## Bounded heuristic and exact acceptance

For each target and one synthetic positive control, use a
deterministic linear-cut search over H entries and common margin t.
Start with -1<=t<=1, entry box constraints and every coordinate
quadratic test H_ii>=t; additionally use all unnormalized pair
directions e_i+e_j and e_i-e_j inside each block, requiring
v^T H_R v >= t ||v||^2. Optimize t via installed SciPy HiGHS linprog
using the independent equality rows. Scale row equations by their
nonzero maximal coefficient or absolute RHS before floating
conversion. The exact rank and consistency procedure is authoritative,
not the solver's rank detection. Use fixed deterministic order and
one CPU thread.

Recompute all block eigenpairs of the LP result. If the numerical
margin looks positive (>10^-9), attempt exact repair by rounding
free scaled coordinates to each of the fixed decimal grids
10^-6,10^-9,10^-12,10^-15, solving pivot coordinates exactly and
checking every one of the 99 exact equalities. Multiply scaled
values back by exact rational B_R. Rigorously accept only if
all 45 pivots of exact per-block symmetric rational LDL are
strictly positive. Numerical positivity or a small residual alone
does not pass. Permit the exact repaired solution to fall outside
the numerical box if it passes exact polynomial equality and
positive rational LDL; the box is only the search restriction.

If no exact acceptance, append up to four lowest offending
eigenvectors of each block, where eigenvalue < t-10^-9, in
increasing eigenvalue order. Round each coordinate to the nearest
10^-8, keep only nonzero vectors, and use the resulting exact
rational quadratic cut with its exact squared norm in the LP.
Convert to float only for the search. Deduplicate exact rational
cuts. If no eligible cut, stop target as unresolved. Cap 12 LP
iterations per target, time limit 1.5 s per LP and overall
300 s / 512 MiB. Any solver failure, inability to preserve strict
LDL after repair, cap or resource failure is unresolved unless
there is a separate exact linear inconsistency certificate.
No LP-derived PSD-class infeasibility is accepted. Preserve all
failed attempts and partial outputs privately.

## Required independent tests

* Positive synthetic target p=L(positive scalar identity in each
  of the four blocks), a known strictly feasible problem; predict
  a candidate with all exact pivots positive. Also deliberately
  perturb a free coordinate and require exact pivot repair and
  all 99 equalities afterward (direct synthetic feasibility test).
* A single R=1 center-function-square Gram verifies the essential
  negative conjugation sign: replacing J_R by the positive identity
  changes its nonzero Fourier polynomial, whose Haar integral in
  the correct Gram is strictly positive.
* Apply the established F7 odd-orientation control, requiring its
  nonzero coefficient in the relevant ordered/symmetrized column.
* Five positive hybrid directed targets retain their prior strict
  Bernstein proofs regardless of this search. No prediction of
  how many possess strict same-degree invariant Grams.
* Two negative allocation controls retain their independently
  verified rational points of strict negative directed value.
  Predict no certified PSD candidate. Recompute the negatives
  from the exact signed polynomial at those points during
  independent verification. A false certification is failure.

## Candidate and independent verification

Seal complete candidate JSON with target, bound, decision
CERTIFIED or UNRESOLVED, exact four symmetric rational blocks or
null, exact rank and input seals, and solver diagnostics as
non-evidence metadata. Check all exact target keys and structural
sizes. For a CERTIFIED target an independent verifier must
reconstruct p and the signed symmetric map using the separate
original-basis route or independently verified direct F7 algebra,
without importing primary solver or repair code. Rebuild the
full polynomial via the original value functions and Haar
projection, comparing exact orientation and every Fourier
coefficient, or use the verified independent Cartesian quotient
and compare the complete directed polynomial. Verify symmetry,
rational field encoding and all 45 exact LDL pivots in the four
multiplicity blocks, together with controls and input/candidate
hashes. No independent solver required: rational certificates
are verified directly. UNRESOLVED remains no Gram conclusion.
These calculations will be independent implementations within
one model family and require independent family review.

Each future primary or verifier uses one niced desktop CPU,
300 s wall, 512 MiB virtual memory, OMP/BLAS thread counts one,
fresh monitor/claim/release, private sealed outputs, no GPU,
new physical acquisition or higher cap. No retry without a
prospective amendment. The separate F5d obstruction of the
diagonal-shift subclass is unaffected by this larger cone.
