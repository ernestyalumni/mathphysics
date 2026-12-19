# YM-N31Ar independent exact interval arithmetic registration

The review of N31 is based on 6f6d39e3b, and its registered
N31A fixtures and predictions are reused unchanged.
This reducer was written using those statements only, without
reading the primary reducer or numerical outputs. It is an
independent algorithm from the principal Bessel positive-series
construction, but is from the same model family and will not count
as its independent-family acceptance.

Use the Bessel recurrence for \(r_n=I_{n+1}(t)/I_n(t)\),
\(r_n=t/(2(n+1)+t r_{n+1})\). Positivity and log-concavity
give \(0\le r_{256}\le \min(1,t/(2(257)))\).
Propagate this interval downward with exact Fraction arithmetic
using order reversal of the reciprocal. Repeating at depth 512
must nest inside the original interval. Use \(x=r_1,w=r_2\).
Bisect the exact two-cube orbit polynomial 80 times.
Evaluate each scalar interval and predictions from N31A.
Where the sign of the affine graph coefficient is negative, use
the known graph radius to evaluate its minimum. Otherwise use
the entire interval of allowed graph eigenvalues from zero to
the graph radius. For both truncations additionally enclose the
whole possible graph spectrum \([0,24]\).
Do not infer a threshold's uniqueness from this grid.

At the two registered times, produce a conservative positive
interval \(0<|s|\le s_{\rm safe}\) whenever the signed response
is resolved. Charge at most half the strict response margin
to the quartic bound in N31 (4), and cap \(s_{\rm safe}\)
by a lower endpoint of the allowed temporal separation radius.
Floor the resulting safe number at 30 decimal places.
All reported signs, windows and directed decimal endpoints
are exact consequences of the rational inputs. Preserve any
unresolved signs or failed predictions.

No raw input files are required. The run is one short
low-memory CPU job, after a fresh resource sample and claim.
