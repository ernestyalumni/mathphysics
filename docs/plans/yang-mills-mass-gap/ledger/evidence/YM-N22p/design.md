# YM-N22p. Registered device compatibility fixture for the G6 sampler

This is an out-of-band CUDA compatibility test for the published sampler source referenced by the N22 readiness audit. It neither opens nor resolves the N22 statistical registration. Do not change the N22 owner branch, acquire any N22 stage, fit an instrument, inspect observables, or seal data for production. The fixture uses its own seed outside all registered production seed bands.

## Pinned source and fixture

- Snapshot: N22 draft df997725, with exact crate tree 74af687fbffda0629cb3c0f1f08793d425baab5f and sampler SHA-256 504e65678b972b77f92d686cf41541c3a606483924764644525a5abb8dc3a913.
- Build the exact crate source on each device with CUDA sm_86 and Cargo offline, locked, release, --features cuda --example joint_boundary_swap. Use separate immutable build roots. Record each binary SHA-256, CUDA version, Cargo version and toolkit architecture. The two binary hashes may differ across builds. Validate joint_boundary_swap audit on each binary.
- Run one compatibility fixture per GPU with sampler arguments run 6 2.3235 6240900001 hot 4096 512 8. The fixture is isolated from any N22 stages and input constants. Never use its output as a pilot or an acquired dataset in N22.
- Expected header exactly N20v1 n=6 beta=2.3235 seed=6240900001 start=hot warm=4096 draws=512 stride=8. Expected 512 records of 1,804 bytes immediately after the newline. The first four bytes of record j, 1≤j≤512, encode the little-endian unsigned integer 4096+8j. Expected footer diagnostics include complete=512 units=8192, with timing host-specific. Compare the raw byte output from the devices and save hashes. No compression is needed for this one audit fixture.
- Predictions: both audits pass, both devices give the exact header and update counters, and the raw streams are byte-identical. If they differ, preserve both files and report the first differing byte and which header or structural test failed. Do not choose a preferred device and do not run an inferential comparison.

## Resource gate and expected outcome

One low-priority CPU for each separate build; acquire the respective RTX 3060 desktop and RTX 3070 laptop claim after sampling each machine and confirming a free slot. Allow 3 minutes for each build and up to 8 minutes per GPU for the single fixture. Keep scratch external where available, <500 MiB each. No retries that change source or fixture without a new commit. After the run release both GPU claims. A passing compatibility test removes one engineering issue for the owner. Frozen N22 design corrections, independent fitting and production reducers, seed collision re-verification and later registration are separate prerequisites.
