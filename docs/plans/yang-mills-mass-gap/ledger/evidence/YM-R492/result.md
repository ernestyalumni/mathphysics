# R492 temperature exchange scout result

Both RTX acquisitions and the independent matrix replay
completed all four chains. The replay checked 15,232 swap
decisions, 3,584 pre-swap field energies and 256 high-rung
post-swap posterior records. Across the four chains the
largest energy discrepancy was 1.14e-13 and the largest
audited posterior discrepancy was 1.84e-15.

All four chains recorded both seam endpoints at the highest
temperature ladder index and at least one origin completing
a round trip between the ladder ends. Chain 1 had a .07422
acceptance rate at the 2.15 to 2.25 exchange, below the
registered .08 minimum. Its largest joint-posterior
half difference was 1.42570. Raw-posterior half differences
also reached 1.05000.

| Chain | Minimum adjacent acceptance | Joint log odds, first half | Joint log odds, second half |
|---:|---:|---:|---:|
| 0 | .09375 | -1.16820 | -.69848 |
| 1 | .07422 | -.59208 | -2.01778 |
| 2 | .08789 | -.58901 | -1.63318 |
| 3 | .08203 | -1.62974 | -.50411 |

The finite log odds include the -0.9 stage-bias correction.
Temperature excursions and observed visits to both seam
endpoints coexist with large fluctuations in the reported
log odds. The short scout gives descriptive mixing evidence
without a calibrated equilibrium error interval. The
per-chain public summaries are included with this result.
