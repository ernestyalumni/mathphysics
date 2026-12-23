# YM-K31B evidence registration

- **Date:** 2026-12-23
- **Lane:** stationary influence and finite-window remainder
- **Type:** exact finite-dimensional derivation; no numerical run
- **Base:** `c1f50868b`
- **Research note:** `notes/YM-K31B-stationary-response-remainder.md`
- **Source:** `YM-GLUE3-block-influence.md`

## Acceptance rule

Accept the response formulas only after distinguishing fixed-kernel initial-law perturbation from
kernel perturbation started at the old stationary law. Accept a stationary numerical bound only
with an independently certified zero-mean remainder and statistical error. Preserve GLUE3's
failed deconfined control and reject finite-window monotonicity or overshoot-free behavior as a
substitute.

## Exact controls

For the displayed reversible two-state chain, the preregistered algebraic expectations are
`a=(1,-1)`, eigenvalue `-1/2`, `b=(2/3,-2/3)`, and
`D_t f=(4/3)(1-(-1/2)^t)`. In particular, the values at `t=1,2,3` are `2,1,3/2`, around
stationary `4/3`. These are exact matrix identities, not simulation results.

## Reduction status

The coordinator checked the product rule, stationarity equation, tail formulas, norm bounds, and
the two-state stationary law. No new measurements or artifacts were produced. Source-reported
GLUE3 numerical values were not independently reduced.

## Adversarial review of frozen commit `4bb00b21c`

Lane D returned **ACCEPT WITH CORRECTIONS**. It verified both response identities, every norm
bound, and the reversible overshoot example. The successor commit removes an unnecessary Neumann
series assertion when `ergodic` could include a periodic chain, and narrows two statements about
GLUE3 so that stationary influence is **uncertified**, not disproved; a direct stationary
calculation is also identified as an alternative to a finite-window remainder. The failed
registered control remains failed. Cross-family review remains pending.
