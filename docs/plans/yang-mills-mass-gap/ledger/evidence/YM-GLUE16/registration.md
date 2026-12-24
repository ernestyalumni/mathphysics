# YM-GLUE16. Registration: one decimation step in the middle range of couplings

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Written before any program for this packet exists.

## Question

The November construction hands over a coarse action at weak coupling. A finite criterion of the kind of YM-GLUE4 needs a coarse action with a^2 sigma of order one. Between them lies a range of couplings that a renormalization group would have to cross without a small parameter. The first requirement for one step there is that the *fluctuation problem* is massive: given the coarse links, the fine field forgets its start and distant boundary values. Without coarse links held, small differences of two coupled runs grow for beta between 1.45 and 2.5 (YM-GLUE14). Do they die out when the coarse links are held?

YM-R516 to YM-R520 treat this step (straight coarse links, factor two) at weak coupling and for a smooth coarse field. The middle range was not examined.

## Setting

SU(2) Wilson action on L^4, periodic, L a multiple of 2b. A link (x, mu) is **held** if x_nu = 0 mod b for every nu different from mu. The held links form lines of spacing b in all four directions; the product of b consecutive ones is a coarse link. Held links are never updated. All other links follow the heat bath of YM-GLUE14 with the same least-squares transport of a small difference and one overrelaxed gauge step after each half-step.
A gauge rotation acts on held links as well: the pair (held links, free links) is compared modulo gauge. This is allowed, because the dynamics is covariant when the held links are rotated along.
The cost is the sum of |d_l| over all links. A history starts with |d| = 1 at one free link.

**Pins.** *Typical:* the held links of a thermal configuration of the whole system at the same beta. The free links are then in equilibrium given the pins. Between histories the whole system runs 30 sweeps, so the pins change. *Special:* flat (all held links 1); random (held links independent, Haar); frustrated (held links +-1 with flux -1 through every coarse plaquette). For special pins the free links run 100 sweeps before a history.

**Quantity.** k = minus the mean over histories of the slope of log n1(T) on the second half of the T range, with its standard error (the quenched rate of YM-GLUE14).

## Runs

| Run | b | L | beta | pins | T |
|---|---|---|---|---|---|
| 1 | 2 | 8 | 1.0, 1.4, 1.6, 1.8, 2.0, 2.2, 11949/5000, 2.6, 3.0, 4.0, 8.0 | typical | 60 |
| 2 | 2 | 12 | the coupling of run 1 with the smallest k, and 11949/5000 | typical | 60 |
| 3 | 4 | 8 | 1.8, 2.0, 2.2, 11949/5000, 2.6, 3.0, 4.0 | typical | 100 |
| 4 | 2 | 8 | the coupling of run 1 with the smallest k, and 11949/5000 | flat, random, frustrated | 60 |
| 5 | 2, 4 | 8 | 10^4, cold start | flat | 60 |
| 6 | 2 | 8 | three couplings of run 1 | typical, second program | 60 |

32 histories with two fields each (16 at L = 12). Four threads, lowest priority. Undecided results are repeated with new seeds and pooled; no run is dropped.
Check for run 5: the rate of the free (Maxwell) field with held lines, from a separate linear program.

## Rule

- The step **contracts** at a coupling if k > 0 by three standard errors, **expands** if k < 0 by three standard errors, else **undecided**.
- *One step of factor two contracts through the middle range*, for typical pins and this coupling of the runs, if it contracts at all eleven couplings of run 1.

## Predictions

1. Run 1: contracting at all couplings, smallest k between 1.6 and 2.2, with a value between .02 and .15. Confidence 65 percent.
2. For beta >= 4 the rate is within 25 percent of the free-field value.
3. Run 3 at 11949/5000: not contracting. Confidence 55 percent.
4. Run 4: flat pins contract faster than typical pins at 11949/5000. Random pins contract: 60 percent. Frustrated pins contract: 60 percent.

## What follows

- *Contracts:* for typical coarse fields one step is a finite problem in the averaged sense at every coupling, also where the whole system is not. The open points are then the supremum over starts and pins, the action after the first step, which is not Wilson's, and the composition of steps.
- *Does not contract:* already one step needs updates of blocks or another choice of coarse variables.
- Neither outcome separates SU(2) from U(1). A single step can work for both; what differs is where the flow goes.

## Before the runs

`one_step.rs` is `coupled_runs.rs` of YM-GLUE14 with 32 changed lines; all its checks were repeated (`check-output.txt`). One trial with beta = 1.8, b = 2, L = 8 and 4 histories was made to measure the speed. It gave k = -.090(2) and is not used, but it was seen before the runs: prediction 1 will probably fail.
Free field with held lines, separate linear program (`maxwell_limit.py`): the rates are in `maxwell_limit.txt`.

## Change to run 5

Written after runs 1 to 3 and the first part of run 2. At beta = 10^4 the transport table of the run mode overflows and every slope is NaN. Run 5 is made at beta = 30 instead (cold start), where the correction to the free field should be a few percent.
Run 2 at 11949/5000, L = 12 is undecided after the first seed (k = .0099(43)). As the rule asks, it is repeated with three new seeds (32, 33, 34) and pooled.
The smallest k of run 1 is at beta = 2.0, so run 4 uses 2.0 and 11949/5000. Run 6 uses beta = 1.8, 11949/5000 and 3.0.

## Second registration: one direction at a time

Written after runs 1 to 5. Result so far by the rule: for spacing two the step contracts at beta <= 1.4 and beta >= 2.6, expands from 1.6 to 2.2, and is marginal at 11949/5000 (L = 8: +.017(5), contracting; L = 12, four seeds pooled: +.007(3), undecided). Prediction 1 failed. Random and frustrated coarse links make it expand also at 11949/5000.

*Idea.* A step of factor two can be made one direction after the other. If only direction 0 is coarsened, every link in the layers x_0 even and every link of direction 0 is held. The free links form separate three-dimensional layers, each held from both sides. In the free field a difference then dies out at .47 per sweep, against .13 for four directions at once (`maxwell_limit.txt`). The program now takes the number of coarsened directions; run 1 at beta = 1.8 is reproduced exactly by the new version.

**Runs**, L = 8, spacing two, 32 histories with two fields:
(7) one direction, typical pins, beta = 1.4, 1.6, 1.8, 2.0, 2.2, 11949/5000, 2.6, 3.0; T = 40.
(8) two and three directions, typical pins, beta = 1.8, 2.0, 2.2, 11949/5000; T = 60.
(9) one direction, cancelling pins: held layers +1 and -1 in turn, direction 0 equal to 1. The two held staples of every free link cancel, so each free layer is a three-dimensional theory on its own. beta = 2.0, 11949/5000; T = 60.
(10) one direction, random pins, the same two couplings; T = 60.
Run 6 (second program) is made for one direction as well, at beta = 2.0.

**Rule.** As before. *A step in one direction contracts at every coupling* for typical pins if k > 0 by three standard errors at all eight couplings.

**Predictions.** (7) Yes, smallest k above .1. Confidence 85 percent. (8) Two directions contract at all four couplings: 60 percent. Three directions do not at 2.0: 70 percent. (9) Expands at both couplings: 60 percent. (10) Contracts at both: 55 percent.

## Third registration: volume, and the plain average

Written after runs 6 to 10. One direction contracts at all eight couplings (smallest k = .152(2) at 1.8). The theorem written for the note needs the decay of the plain average A(T), not of the mean logarithm; the output files contain both. From here on both are reported, and a statement about decay must hold for both.
(11) One direction, typical pins, L = 12, T = 40, 16 histories with two fields, beta = 1.8, 2.0, 11949/5000. (12) The same at beta = 1.8 with T = 80, L = 8, 32 histories, to see that the decay goes on.
**Prediction.** Within three combined standard errors of L = 8; (12) the same slope on the later window. Confidence 85 percent.
