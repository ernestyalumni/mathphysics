# C0r post-radial directed tail calculation receipt

Both readers were frozen before arithmetic (primary 626a8ad8f,
independent 3410416b0). The primary completed once with exit status zero
and passed exact coefficient enclosure, fusion dimension, finite tensor
partition and endpoint ordering checks, with no GPU. The independent
hybrid contraction gave identical exact values across all 105 fields.
Both CSVs are bytewise identical, SHA-256
c9bace3143f555727655e79a7b039e67ddf07a2ceecc97a6a71ef42d6975c6cb.
This is same-family independent exact arithmetic agreement. The
post-radial mathematical formula still requires cross-family review.

The primary exact endpoints imply the following decimal upper displays
(rounded upward). These are allowances, not estimates of the actual
row tail or the sign of a cap-specific margin.

| Cap | Four raw pair moment error | Raw mean error | Raw Z error | Joined row L2 error | Largest normalized signed charge |
|---:|---:|---:|---:|---:|---:|
| 1 | .186502 | .037486 | .135305 | .279303 | 1.945202 |
| 2 | .002565 | .000423603 | .001544691 | .007872296 | .024899341 |
| 3 | .0000138640 | .00000193814 | .00000706834 | .000128592 | .000127511 |
| 4 | .0000000356410 | .00000000423715 | .0000000154528 | .00000716312 | .000000312766 |
| 5 | .000000000051729 | .00000000000490228 | .0000000000178785 | .00000705250 | .000000000428783 |

All four caps 2--5 improve the respective pre-radial C0 bounds for the
raw pair and joined row errors. The predicted one-percentage-point
charge discriminator passes at caps 3, 4 and 5 and fails at caps 1 and 2.
In particular the cap-three raw pair allowance improves the old .051205
bound by more than three orders of magnitude. The cap-three largest
normalized signed-test charge is below .000128. This can carry a
sufficient finite-cap margin of the corresponding size to full spin
once the mathematical formula is independently accepted. Cap two has a
larger charge but can still suffice if its actual directed signed
margins exceed the individual allowances. We have no such uniform
finite-cap sign. The cap-four/five joined-row norm displays approach
the auxiliary outer cutoff's conservative global omitted mass bound;
this does not affect the much smaller pair-error calculation.

The fixed coefficients are for the actual named isotropic coupling,
with rigorous tails for the specified rim regulator. This is not a
physical connected-corner moment calculation, a uniform ancestor
certificate, or a continuum conclusion. The next substantive target is
the actual complete cap-two/three set of directed row moments, with
finite-cap margins compared to the registered individual charges.
