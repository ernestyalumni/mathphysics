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
