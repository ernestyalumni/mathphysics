# N28b registration — iterative conditional vacuum witness

This is a secondary comparison to N28, registered before opening any
absolute correlator amplitudes. It depends on the N28 registration
647c7b906 and uses the sealed same-point streams, integrity checks,
statistics, intervals, fixed unit/GEVP directions and grid from N28.
The primary N28 paper, reducer and decisions remain unchanged.

For each point, \(d\in\{1/45,1/80\}\), and \(k\in\{0,3,6,10\}\)
separately, run the following deterministic method.

1. Initialize the class grid numerators to zero and \(q=g_*\) with
   the original rational g-star constants.
2. At every stage put \(H=q^3 g_*\). The nuisance allowance is \(H\)
   for G/P nonrest, \(4H\) for E, and \(4(H+H^2)\) for G0.
   Apply the original registered ratio test at t=0,...,3 to every
   eligible fixed direction using this allowance and the same
   rational correlation intervals. Retain the largest grid numerator
   seen through this stage in each class. Preserve the earlier
   selected candidate on a tie.
3. Compute \(S=\sum_c m_c (x_c/10^8)^n\), \(Q=\sum_c m_c
   (x_c/10^8)^{2n}\), and \(m=\max_c (x_c/10^8)^n\), where \(m_c\)
   is the original distinct-state multiplicity.
   Record the exact comparisons \(S\ge g_*\) and
   \((1+S)^2/(1+Q)>U_d\). The first uses weak inequality because the
   paper proves \(g<g_*\) strictly. If either comparison holds there
   is a conditional exclusion, subject to the interval integrity gate.
4. If unresolved interval incompatibility occurs at k=6 in any
   stage, record it and exit the primary N28b comparison as unresolved.
   Other k values retain the N28 sensitivity convention and omit such
   candidates. In the absence of exclusion or a gate failure update
   \(q'=g_*-S+m\). Stop if \(q'=q\); otherwise replace \(q\) by
   \(q'\) and continue.
5. Stop after at most ten stages including the original N28
   allowance. Report the stopping reason (conditional exclusion,
   primary interval incompatibility, stable q or ten-stage cap).
   For each stage record q, H, both sums, exact comparisons, class
   weights and their changes, and every incompatibility. Record the
   final selected directions and delays.

No optional off-diagonal nuisance refinement is used. The method
retains all original assumptions and does not replace the original
N28 result. Both independent model-family source freezes and the
paper review are required before reliance.

## Controls and predictions

Use the original N28 rational two-level and excited-only null
controls. A new legal-seed fixture at n=6,T=24 has transfer eigenvalues
\(1,2/5,2/5,3/10\). Its two 2/5 states and 3/10 state are chosen in
three distinct neutral or charge sectors. Each corresponding
unit-norm observable is the off-diagonal swap from the vacuum to its
state and zero otherwise. Exact correlators use the full period
normalization \(Z=1+2(2/5)^{24}+(3/10)^{24}\). In addition include
an excited-only swap between the two 2/5 states as a distinct
probe of the nuisance bound, with no new state count. Verify
\(S<g_*\), no exclusion by the purity comparison, no certified
weight above its true excitation weight, \(q\) remaining at
least the true maximum excitation weight, and monotone weights
and nonincreasing q. At this fixture the first reduction is expected
to tighten q and H substantially. Also test an exact equality
\(S=g_*\) as a stopping inequality directly, using artificial
rational weights for that check.

No directional claim is made about any archived data result besides
monotonicity. Whenever its initial stage already excludes and
has no gate failure, N28b must exclude. It may exclude additional
points or envelopes, remain unchanged, or encounter interval
incompatibility under a tighter allowance. No later choice of
iterations, direction set, delays or uncertainty multiplier will
be made from the data. No new sampling or hardware run is needed
beyond the single low-priority CPU reader.
