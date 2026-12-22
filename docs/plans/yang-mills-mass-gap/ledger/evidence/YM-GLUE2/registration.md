# YM-GLUE2. Registration of the computations

Session `claude-opus56-obstruct`, branch `ym/YM-GLUE2-claude-opus56-obstruct`, base master 087cfdb1a.
Program: `Rust/exact-transfer/examples/ym_glue2_obstruct.rs`. Coupling beta = 11949/5000, weight exp(beta sum tau(U_p)), tau = (1/2) Re tr.

**Seen before registration (exploratory, double precision, not evidence).** rho_0..rho_5 = .7712, .7253, .6460, .5787, .5265, .4855;
sigma(2,2) = .9231; the root .13103077 of 18 rho_0 = 1; a coarse scan of the residual field with its maximum at zero.
The corresponding lines below are therefore confirmations and not blind predictions.

## Definitions

    rho_l(beta) = int_0^1 sinh(l beta w) sinh(beta t) dt / int_0^1 sinh(l beta w) cosh(beta t) dt,  w = (1-t^2)^(1/2),
    rho_0 = L_1(beta)/I_1(beta)  (modified Struve over modified Bessel),
    sigma(a,l): the same with a beta t in the second factors.

An exterior link k is *good* for a block B through a face p_0 containing k and a link of B when every other face that contains k and a link of B
has an exterior link that lies in no other face touching B. For a link i of B in p_0 let l_i be the number of other faces at i that
are not single (contain a second link of B), plus one if exactly one other single face at i exists, plus two on a slice (two temporal mixtures).

## Runs and decision rules

1. `exact`: rational enclosures (positive series, tails by a geometric bound, 3.1415926 < pi < 355/113). PASS if the lower ends satisfy
   rho_0 > 77/100, rho_0^2 > 1/2, rho_1 > 18/25, rho_2 > 16/25, rho_5 > 12/25, sigma(2,2) > 23/25. A failed line is reported as failed.
2. `geom`: enumeration of faces and good links for the single link, the corner, the two-corner block (radial directions e1,e2,e3 and
   e1,-e2,-e3), cubes, and the layer (slice links and the temporal links of one slab), on Z^3 and Z^4.
   The Dobrushin-Shlosman sum is excluded for B if sum_k max_i rho_(l_i) > |B|, with the rational lower ends of run 1.
   Predictions: exterior faces 4, 21, 34 on Z^3 and 6, 39, 68 on Z^4; excluded for all three blocks in both cases; slice cubes excluded for 2 and 3
   sites per side and not decided for 5; the layer not decided at this beta.
3. `pin`: Monte Carlo test of the lemma on the corner, with fixed exteriors on Z^4 and with frames integrated on a 4^3 slice.
   The lemma fails if an estimate of E sgn(t) lies below rho_l by more than five standard errors.
4. `layer`: numerical. Terminal slice between two flat slices, side L = 4, 6, 8, 12; m2 = E|L^-3 sum phi_v|^2 for the relative frame phi.
   Reading: order if m2(12) > .05 and L^3 m2 grows at every step; no order if L^3 m2 changes by less than 20 percent from L = 8 to 12; otherwise inconclusive.
   Prediction: order. Reason: the effective coupling after integrating the slice link is near 1.1, above the critical coupling .936 of the O(4) model (from memory, unverified).
5. `bulk`: numerical. Periodic 8^4 lattice. Mean plaquette (prediction .627 +- .003), mean of A(beta|c|)^2 with A = I_2/I_1 and c the staple sum
   (prediction .70 +- .03), and the mean over the actual law of the row sum of single-link influences when a neighbor is resampled
   (prediction between 1 and 4).
6. `float`: numerical. Recomputation of the numbers of YM-N38jar-opus Propositions 1, 3, 4, 5; thresholds in beta; the one-face response; the published
   thresholds .1310308, .36659 and the numbers (6)-(8) of Minier, for comparison.

Runs 1, 2 support proofs. Runs 3 to 6 are checks or numerical evidence and support no exclusion. Each run is meant to take less than about one minute on one thread at nice 19.

## Addendum A, written after runs 1 to 6 and before run 7

7. `row`: numerical. Row diameter of the terminal slice with the links outside the block fixed and all frames integrated (periodic slice of side 4, one-step return).
   Blocks: single link, corner, two-corner. S = {the link}, the three links of the corner at e1, the five links of the two-corner at 0.
   Exterior links +1 or -1, ancestor and pin equal to the exterior there. Two ancestors: +1 and -1 on S (+1 on the other block links).
   Variants: pin +1 on S or the quaternion i on S; lateral single staples at S all +1, all -1, or of alternating sign.
   t = sum over S of the real parts. The lower bound of the diameter is (E sgn t at the first ancestor - E sgn t at the second)/2.
   Reading: the bound .57735 (q = 1/2) or .70711 (any q < 1) fails numerically for a block if some variant exceeds it by five standard errors.
   Prediction: single link between .5 and .75; corner and two-corner above .70711.
   With fixed frames the statement is proved (rho_0 > .77) and does not use this run.

## Addendum B, written after run 7 and before run 8

Run 7: the corner exceeds .70711 (.801(9)); the prediction for the two-corner block failed (largest value .431(17)); the single link reaches .543(7).
A value of run 7 is a lower bound for one pair of ancestors, so a small value does not bound the diameter.

8. `row2`: numerical, same estimator, pin i on S, lateral signs alternating along the list of lateral single faces at S. Blocks: corner, two-corner.
   Flip sets S: the links at e1, the links at e2, all links of the block. All variants are reported. Same reading as run 7; six variants, no further search after this run.
   Prediction: for the two-corner block the set of all links exceeds .70711.

**Repair of run 8.** The first execution stopped at its last variant (two-corner, all links): a single face without a private exterior link has no place for its sign.
The output is kept as `row2-output-crashed.txt`. Repair: such a face keeps the sign +1. No other change; the run is repeated in full.
