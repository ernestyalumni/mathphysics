# YM-R138c | Independent arithmetic review of the local entropy constants

## Result

All eleven exact comparisons passed. The third outward-rounded interval for each margin lies inside **both** earlier outward-rounded intervals. The smallest verified lower margin in this set is
\[
     \phi(61/2000)-591/10000\ge 58425111136381\cdot10^{-18}.
\]
The two root signs and monotonicity of \(\phi\) give the tighter bracket
\[
 0.059402774421762558 < \phi(w_*) < 0.059459153418451413.
\]
Here the strict signs use a root strictly between the two rational endpoints and strict monotonicity of \(\phi\) there. This check does not prove uniqueness of the root.

## Labels

Independent exact arithmetic certificate. It checks constants, not the entropy optimization, the moment extension, the finite recursion or the physical seed.

## Evidence

The starting record is the YM-R138 design at 23ce5e37. Opus 5.5 received only that design and an instruction to implement range reduction and a third rational enclosure. Neither prior source nor prior numerical output was in the input. Its response SHA-256 was `222872749adc06777b0dc781d3774fd315d81e456ec3665c0114f6e77e8f9720`. The coordinator checked the formulas and changed introductory wording and failure reporting, including a nonzero failure exit, without changing the arithmetic. The independent implementation was frozen at 9c93b798 after registration at c1e2363e.

Write \(x=2^e m\) with \(1/2\le m\le1\), set \(y=1-m\) and sum \(y^k/k\) for \(1\le k\le n\). The remainder in \(-\log m\) lies in
\[
 \left[0,\frac{y^{n+1}}{(n+1)(1-y)}\right].
\]
Apply the same enclosure at \(y=1/2\) to evaluate \(\log 2\), accounting for the sign of \(e\). The source uses rational arithmetic for interval endpoints, checks every width before printing and rounds each lower and upper endpoint outward. The earlier display used units of \(10^{-9}\), the new one uses \(10^{-18}\). The static verifier multiplies each earlier displayed integer by \(10^9\) before comparing.

For a read-only check from the plan directory, run `python3 -I -B ledger/evidence/YM-R138c/compare.py`. This checks the two records and the frozen implementation without executing it. The original exact evaluation ran once, on one CPU, using Python 3 in isolated mode and the frozen source as standard input. The output is `ledger/evidence/YM-R138c/third.txt`.

## Not done / not checked

No Wilson data have been used and no physical coupling range has been inferred. This review does not extend the local obstruction to finite changes of scale.
