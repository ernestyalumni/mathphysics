# YM-R494a. Exact half-line certificate controls

Use R494 at 0ef2240d with rational shell \(z\in[1/2,2/3]\).
All statements are on rational measures and arithmetic,
not on Yang–Mills data. Emit canonical exact fractions
with explicit numerator and denominator. Both independent
readers must agree on the complete output.

1. For \(n=2,\ldots,8\), place \(\lambda\) masses 1 at
   \(z=1\), 2 at \(z=1/4\), and \(1/4096\) at
   \(z=7/12\). Use (26) with roots \(1,1/4\).
   Report true shell mass, exact polynomial bound, and
   its slack. Use the same certificate with per-moment
   interval radius \(2^{-20}\) and \(2^{-40}\).
   Predict both exact and inflated bounds are at least
   the true shell value and the smaller radius always
   gives the tighter bound.
2. For \(n=2,\ldots,8\) use \(2n+1\) base nodes, the
   \(n\) nodes \(j/[12(n+1)]\) for \(j=1,\ldots,n\),
   and the \(n+1\) nodes \(1+j/(n+1)\) for \(j=0,\ldots,n\).
   Base weights are \(1/(2n+1)\). Insert \(z_*=7/12\)
   with half the allowable weight from the R494
   Lagrange construction. Verify positive weights and
   exact equality of all \(2n+1\) moments, and report
   the strictly positive inserted shell weight in
   \(\nu\).
3. Put unit \(\lambda\) weights on \(7/12\) and on 2.
   For \(n=3,\ldots,8\) the polynomial \(1-z\) passes
   nonnegativity on \([0,1]\) and dominates the mark
   on the selected interval, but its actual expectation
   is negative. Report the negative invalid bound and
   positive true shell weight.

Freeze Python rational primary and a second model-family
derivation and implementation before running. One niced CPU
per machine for a short check. Report exact arithmetic
identities independently of any pressure or gap conclusion.
