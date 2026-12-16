# YM-R452. The two-sided charge gauge calibration

The independent primary and Opus implementations produce identical directed 27-record outputs, including exact six-bit input normalization inherited from R447. Case A's charge upper endpoints improve the ordinary transfer denominators and raise the final bounds:

| Policy | Lower ordinary cube ratio | Last-leg interval |
|---|---:|---:|
| Scalar | 0.242321616487601 | [0.372863582819587, 1] |
| Single electric cut | 0.595142626274373 | [0.683507138141979, 1] |
| All eight electric sectors | 0.595276180919826 | [0.683607552181349, 1] |

In each charge-resolved policy the 32 basic charge upper endpoints are below one and the resulting intervals improve on every one of the 152 narrowed nonbasic edges compared with the no-charge variant. The one-cut method captures nearly the entire improvement at the target. Disabling backward longitudinal propagation gives the same displayed target endpoints. Disabling the nontrivial upper endpoints recovers R449's one-sided results. No upper endpoint excludes the actual seed on either interacting box. The constant-action control remains unity.

The primary's initial run raised a missing `math.prod` import in the constant-weight validation. That run and the original independent output were preserved. The sole import was corrected in 76125fbf and the same sealed data rerun. The primary and unchanged independent outputs agree byte for byte. Initial design fe649951, schema 88ceb2fb, frozen primary f0e8c991 and independent 886bc375. The shared exact table is pinned by d10362a5eab991378aba1cfbcbcdf90dd5ddc5c49de946eeb455d3e0d1a00471. These are finite binary-gauge transfer bounds. The weak-coupling SU(2) lattice and continuum hypotheses are still open.
