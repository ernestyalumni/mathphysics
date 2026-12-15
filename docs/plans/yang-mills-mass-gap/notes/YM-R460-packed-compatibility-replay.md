# YM-R460. Packed Wilson mask replay restores exact prefix coverage

The packed primal reducer and Grok 4.7 inactive dual reader agreed
on all 2,304 small-cell masks, all 1,024 G6 plane witnesses and the
full registered 128-mask G6 exact prefix. Every exact G6 prefix
classification was incompatible in both sampling backgrounds.
The new reader met its predeclared work limit for the whole prefix.
The baseline sparse CPU run on the R453 branch retains its original
plane-only decision. Its capacity failure was resolved for this
separate bounded comparison.

Counting the optional pure-plane witnesses outside the prefix gives
the complete-trajectory harmonic interval [0,447/512]. The
unclassified nonwitness masks remain possible compatible cases.
This interval describes the sealed samples with unresolved records.
The exact prefix is not a complete-trajectory or equilibrium
confidence interval. The original G6 prediction for the complete
trajectory is unresolved in this replay.

The packed source pin is `4b321965`, compiled source SHA-256
`9d250412b77596710d957cd5bc31d670e88267ab32fac33e433a7806a402c5e3`,
and independent source pin `f1db1514`. Compatible witnesses in
other cells and the fallback limitations can be checked using
`ledger/evidence/YM-R460/`. No new chains or production seed
data were acquired.
