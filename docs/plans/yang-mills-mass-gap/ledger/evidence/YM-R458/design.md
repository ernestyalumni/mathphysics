# YM-R458. Sharp two-period envelope calibration

Use the sealed R454 160-row exact input stream. Its canonical SHA-256 is
`01ed3a83ea8822024bb861afc69ee0086f37269c17689c994406c908ea1049fb`.
The exact two-period method must not use 2t data as an input to the
envelope. Use the moment at 2t only to check the reported lower bound.
Compare scalar, best of seven one-cut pairings, and all eight sectors,
using t=4 and s=1,2,3, with multiplicative trace intervals from the
same five R454 input uncertainty levels. Expose 12 decimal places,
rounded downward, using at least 96 bisection steps. For the rounded
block endpoints require a proven width below 1e-14 on this fixture
and compare complete records from an independent model-family reader.
If two enclosures straddle a 12-place decimal boundary, compare their
certified overlap, preserving the differing digits. Treat a missing
or inconsistent row as a failed comparison.

Predict dominance over each matching R454 certificate using identical
input intervals and grouping, with strict improvement above 1e-6 in at
least one nonconstant case at exact input. At exact input the fully
resolved sharp bound must exceed or equal the coarser bounds. Keep
comparisons within directed endpoint error tolerances. The Z fixture
must attain unity with exact input. Exclude the R449 envelope from
strict predictions when it is already sharp; compare it as a baseline
at s=2 and compare its global maximum with the other source periods.

Also test two abstract positive eigenvalues 1 and 8/25 using only s=3,
t=4 and no charge split. The exact data must recover the target purity
at least exp(-1/45) and certify it; R454 using the same two inputs must
leave it uncertified. Use 2t solely as a held check in this fixture.
This is an abstract transfer, without a Wilson or laboratory claim.

Freeze both readers before arithmetic. Use at most one niced CPU per
reader and sixty seconds per command. No GPU is necessary.
