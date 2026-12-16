# YM-R464a. Independent exact twisted-curl comparison

The direct CUDA program applied the indexed twisted curl and its
literal transpose to the original edge basis. Both CUDA devices
and an independent Kimi K3.1 Laurent-walk program on ARM64
matched byte for byte on all 400 power traces, each in two
registered primes. The five shapes include a pair of parallel
oriented links on a side of length two and two unequal-side
rectangles. All eight holonomy sign masks were checked. The
registered identity diagonal and first-power 12V checks passed.

The source and binary pins used in replay are in `b7ff7b9d`.
The canonical exact stream SHA-256 is
`020637d359383d9b858f83a621cb95fc5811a807fccdcb52ce44ce1f2268fd92`.
The output is archived under `ledger/evidence/YM-R464/`.
This checks the discrete signed-curl Hessian and orientation
conventions. The nonlinear rotor estimates, their semiclassical
localization, and any shrinking-mesh limit are separate inputs.
