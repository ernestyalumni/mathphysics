# YM-K31D evidence registration

- **Date:** 2026-12-23
- **Lane:** adversarial gluing and continuum-scaling review
- **Type:** exact countermodels and conditional semigroup derivation; no numerical run
- **Base:** `68731f9f9`
- **Research note:** `notes/YM-K31D-gauge-gluing-running-gap.md`
- **Source:** `YM-GLUE5-static-domination.md`

## Acceptance rule and exact controls

Require the two-path `Z_2` model to have local costs `(0,0)` but global cost one, verified by the
cycle holonomy. Require the two-state scaling model to satisfy
`lambda_n=1-2p/n^2`, `a_n=1/n`, `S_n=n^2`, physical gap asymptotic to `2p/n`, and block
contraction tending to `exp(-2p)` with physical duration `a_n S_n=n`. Reject any continuum claim
that omits running scale, volume-uniform transfer conversion, or semigroup approximation.

The conditional theorem is accepted only with its vacuum-projection convergence and explicit
partial-isometry hypotheses; lattice Wasserstein contraction alone is not an `L^2` input.

## Reduction status

The coordinator checked the local gauges, global holonomy obstruction, stabilizer criterion,
two-state asymptotics, spectral-radius step, floor-loss constants, and final spectral-gap
argument. No native Wilson quantity or continuum object was computed. Independent adversarial
and cross-family review remain pending.
