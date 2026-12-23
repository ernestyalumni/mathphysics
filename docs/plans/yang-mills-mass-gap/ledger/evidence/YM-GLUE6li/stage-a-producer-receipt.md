# GLUE6li Stage A synthetic/timing producer receipt

The initial zero synthetic attempt at source 2cfb93c0c
completed its kernel with max_attempts=1 but failed raw
pin-header validation before its final manifest. The
first directory, raw body, failure JSON and logs remain
preserved. No benchmark or timing probe occurred on
that first source.

The separately registered header-only correction
39d4f67e1 was independently diff checked before retry.
No field update or geometry changes. The corrected CPU
rebuild completed exit0 in32.80s peak RSS335200 KiB,
source SHA

    09c5cc916e2c813383020d319b6e3940f1cf4d43114811e7bbf48e8d6c556bd4

and executable SHA

    0d87d4ecf1e96f5feab846723e485b30d2fbdc3b001002aff5fac60dc927e8ad

The independent geometry control reader60ec40232 matched
all426 compact IDs, 248 squares, stage/pin/staple geometry
and source schemas, geometry receipt SHA

    310364dc77a27b29702226fa92275bf00706690dcc8687b09afde8552b897e53

After that gate and the independent repair confirmation,
exactly one same-seed zero retry was dispatched using
the corrected binary. All three authorized Stage A
invocations completed exit0 and sealed their raw and
manifests on this corrected source:

| Cell | Manifest SHA-256 | Wrapper wall s |
|---|---|---:|
| zero retry | a76a07a8941fc3fc0440f108720fd45867b1a5f47300abe5374e73c1c0b82670 | 0.42752553592436016 |
| benchmark | e8a960560d923059bba6332c12b37a0d32ded4a0e3236ed7ff58e2b3ee4c4412 | 0.731035138014704 |
| outer probe | 16807c96216297513ce31940010ee587bdafdcc8e1b8b4c2c11b30a1fb2dcd4e | 0.4174437429755926 |

The manifest inventory SHA is
baaea78d94ae61a955bf7ca1b3ecea21afaadf52f40a991a11b512d1c12c5188.
The registered planning formula yields

    T_plan = 2*(108*0.4174437429755926
                +8*0.731035138014704)
           = 101.86441069096327 s < 240 s.

Largest host peak RSS150248 KiB (outer probe). The
two compact synthetic runs used1766328 explicit device
bytes. Zero producer maximum attempts1 (all free paired
updates and endpoints common), benchmark maximum89.
Outer probe exactly ten rounds from the identity start.
No stationary-target outer pins were acquired.

The independent Stage A raw/timing interpretation
is still required before Stage B dispatch. The
independently generated local Kimi Stage B reader
7f76e3962 is frozen source-only and has passed its
separate manufactured controls, as reported by PI.
All CPU and GPU claims for Stage A were released.
