# YM-R107p. The first correction in 1/beta to the short-side cost on a small twisted torus

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Packet YM-R107p, branch `ym/YM-R107p-claude-mac-b-first-correction`, from `master`. Registration `ledger/evidence/YM-R107p/registration.md`, committed before the programs (c02db95a). This is step (a) of row 4 in YM-SYN2. It concerns Z^2 x (small twisted torus) and not R^4. It is not a step of a proof: it says nothing about the remainder.

## Result

For SU(2) with a center twist in the small plane, the cost of YM-R107, Theorem 8, on the box (n, 2n; l, l) is kappa_G + kappa_1/beta + O(1/beta^2), in both flux sectors. I computed kappa_1 as a finite sum of diagrams with two loops.

| l | 2 | 3 | 4 | 6 | 8 | 12 | 16 | limit |
|---|---|---|---|---|---|---|---|---|
| kappa_G, n = 3l | .01942 | .00799 | .00559 | .00425 | .00384 | .00357 | .00348 | .0034 |
| kappa_1, n = 3l | .00548 | .00168 | .00096 | .00077 | .00081 | .00088 | .00092 | .0010 |
| kappa_G, n = 4l | .00145 | .00049 | .00031 | .00022 | .00019 | .00018 | .00017 | .00016 |
| kappa_1, n = 4l | .00073 | .00017 | .00008 | .00006 | .00006 | .00006 | .00006 | .00007 |

1. **The first order does not use up the budget.** For the shape (3l, 6l; l, l) of YM-R110 the cost tends to .0034 + .0010/beta on fine meshes, against the threshold 1/19 = .0526. In the continuum limit 4/beta is the coupling g^2 at the scale of the small torus, to this order. The first order alone would reach the threshold only near beta = .02, where the expansion means nothing. The stop rule of YM-SYN2, row 4 (a), is not reached.
2. **The budget is larger than quoted.** YM-R110, YM-R115 and YM-SYN2 quote 1/19 - .0194 = .033. That is the value for side l = 2. If the comparison is made with the Gaussian theory on the fine mesh itself, it is 1/19 - .0034 = .049.
3. Aspect 2 fails already without interaction: kappa_G tends to .0687 for (2l, 4l; l, l). Aspect 3 is enough.
4. **What limits the size of the torus is not this term.** YM-R107, section 8, finds masses 18 percent below the Gaussian value for l = 4 near beta = 2.5. At first order the mean shift of the energies is only .2 to 1 percent there (l = 4, second side 4 and 8). So higher orders, or effects outside the expansion, decide how large the torus may be. The measurement designed in YM-N15 is the way to see it.

## Labels

- kappa_1 and w_1: **reproduced** numerically (finite sums in double precision, two values of a gauge parameter, an independent simulation). No interval arithmetic.
- The expansion itself (existence of the coefficient, equality in both sectors): YM-R107, Theorem 8, by the Laplace method, with one more term. **Paper proof, standard.**
- Limits for large l: fits, no error bound.
- Items 2 and 3 for l up to 16: exact evaluations of the Gaussian formula in double precision. Item 4: assessment.

## Evidence

**Method.** Links are (sqrt(1-|y|^2), y) times the flat connection, so that each color has its own periodic or antiperiodic momenta and no zero modes. One plaquette is |V1 V2 - V4 V3|^2/2. There are five parts: cubic vertex squared, quartic vertex, Haar measure, and two ghost terms. Propagators are finite sums over momenta, diagrams are finite sums over positions (`first_correction.rs`). On a fixed box log Z_a = beta |P| - (9V/2) log beta + const + w_1/beta + O(1/beta^2), and kappa_1 = 2 w_1(n, 2n) - w_1(2n, 2n).

**Checks.**
1. *Gauge parameter.* w_1 is the same for alpha = 1/2, 1, 2 to 12 digits, although each part changes by up to a factor of two or changes sign (`checks.txt`).
2. *Infinite volume.* w_1/(6V) = .1513826 on 16^4. The known second coefficient of the plaquette is .15138 (from memory, unverified).
3. *By hand.* On the box with one site the integral over four matrices can be expanded directly: 3/4 - 5/8 + 1 + 5/8 - 1/2 = 5/4. The program gives 1.250000000000.
4. *Simulation.* A separate program (own lattice, Metropolis, `tiny_mc.rs`) gives w_1 on tiny boxes. The volume times the bulk value is the alternative that ignores finite size.

| Box | Simulation, all couplings | Same, beta at least 10 | Diagrams | Bulk value |
|---|---|---|---|---|
| (1,1;1,1) | 1.300(18) | 1.280(24) | 1.2500 | .908 |
| (3,2;1,1) | 5.901(47) | 5.889(98) | 5.8605 | 5.450 |
| (4,2;2,1) | 15.92(17) | 15.44(46) | 15.660 | 14.533 |
| (2,2;2,2) | 14.25(22) | 15.4(8) | 14.295 | 14.533 |

   The bulk value is excluded on the first three boxes. The last box does not decide. The first value is 2.7 standard errors high, although 5/4 is exact there: the fit stops at 1/beta^2 and is biased when beta = 8 is included.
5. *Integration of YM-R107.* On (2,4;2,2) kappa_1 = -.300. The integrated costs 4.860(15), 4.869(15), 4.876(15), 4.880(15) at beta = 6, 8, 10, 12 lie .8 to 1.2 standard errors above 4.8924 - .300/beta. They are correlated, and the test is weak.
6. *Transfer matrix.* For long boxes kappa_1 divided by 2n e^(-omega n) tends to a constant, as it must (l = 2: .0750, .0757 at n = 10, 12 with L_2 = 4).

**Predictions.**

| Prediction | Outcome |
|---|---|
| kappa_1 positive for (3l,6l;l,l) (75 percent) | holds |
| Between .005 and .06 for l = 2 to 8 (70 percent) | **failed**: .0055 at l = 2, below .002 from l = 3 on |
| Change below 10 percent from l = 6 to 8 (75 percent) | holds (5 percent) |
| Less than a quarter of the budget at beta = 4 (75 percent) | holds (half a percent) |

**Commands.** `rustc --edition 2021 -O -C target-cpu=native first_correction.rs`; `./first_correction k n L2 l l [alpha] [threads]`; `./tiny_mc L1 L2 l3 l4 beta sweeps seed threads`; `python3 limits.py kappa1.txt`; `python3 fit.py mc.txt w-boxes.txt`. The random streams depend on the number of threads (four in all runs).

## Not done / not checked

- No bound on the remainder, for any beta.
- The next order, where the running of the coupling enters, was not computed.
- The shift of the energies was read from long boxes as a mean over two polarizations (-.076/beta at l = 2 and +.004/beta at l = 4, both for L_2 = 4; -.019/beta at l = 4, L_2 = 8). At l = 2 YM-R107 measured -.16/beta for one polarization. I did not separate the two.
- No search of the literature was made. Calculations of this kind on a twisted tube are classical.

## Questions

1. To the author of YM-N15: with the first order this small, is l = 4 near s = .25 still useful, or should the first cells be s = .5 and .75, where the masses are known to move?
2. To the PI: do you agree that the budget should be compared with the Gaussian theory on the fine mesh (.049), not with a coarse lattice of side 2 (.033)?
