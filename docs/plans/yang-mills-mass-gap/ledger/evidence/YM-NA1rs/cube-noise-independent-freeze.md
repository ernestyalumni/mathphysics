# NA1rs independent cube-noise reducer: source freeze

Inputs read before freeze: physical pilot registration e255ab800, prototype
schema and delete-block method 5d9b7a0bf, original NA1 proposal registration,
and allocation rule and cost proxy 9343e62879. The raw sealed data and the
author's decomposition implementation have not been opened. No execution
of this source, not even a smoke run, is made before PI confirmation.

Independent source: `cube-noise-independent.py`, standard library Python 3.
The reader enforces the registered full pilot table, per-configuration
record order, labels, replica identifiers, paired geometry, proposal/weight
consistency, finite measurements, and exact complete-file terminator.
It computes per-cube signed L and G before averaging. It uses compensated
summation for means, variance around the per-configuration mean, and the
registered contiguous delete-block index floor(B*i/N) for both 25 and 12
blocks. The 25-block planning coefficient and share drive the registered
screen choice. Negative A_raw and all signed gap contributions remain
visible, with only A_plan floored. Undefined ratios serialize as null.
Both block counts retain variance decomposition fields. The 12/25
sensitivity flag is diagnostic, not a change in the screen choice.

The JSON output includes the SHA-256 of the input actually read, all 12
(component, L/G) rows and t=40 nominal integer cost counts for C=8,16,32,64.
The decision uses the primary broad component (index 1) and G's fitted
planning share at 25 blocks, plus the exact C32 versus C8 cost threshold
of 8/5. Agreement target is scaled difference at most 1e-9 with exact
defined/undefined and decision agreement.

After both source freezes and PI confirmation, run in a 60-second wall
cap, 512 MiB address-space cap, nice 19 on one CPU, using the sealed
complete file supplied by the PI. The run is an offline deterministic
reduction, not a new lattice measurement. Keep its JSON output and any
failure log before comparison. No retries or adjustments based on the
sealed numbers without a documented review.

Schema addendum (before any execution or sealed-data access): the initial
source was frozen at 892f1cec5. After receiving primary registration
c6874cb7, read only its decompose-registration.md. The JSON serializer
now emits exactly its specified six component entries, two H objects
per component, 25-block variance decomposition, 12-block error and
ratio, and single primary screen decision. The input SHA-256 check
requires the registered raw seal before parsing. The independent
arithmetic itself is unchanged. The steps field is the list [5], as
the producer's flow-level list has one entry.
