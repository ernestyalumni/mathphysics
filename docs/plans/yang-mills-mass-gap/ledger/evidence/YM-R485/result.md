# YM-R485 Fourier results

Both RTX devices and the independent Kimi-derived ARM
reader agree on all 36 core rows and nine stretch rows.
The largest component discrepancy is 1.09e-12. The
exact disk and pure-gradient controls pass. The ARM
reader also emitted a checked pure-gradient row at each
stretch mesh. All three additional controls pass and
remain outside the shared row count.

The four-dimensional entries below are
[B_n(q)-B_n(0)]/[4 sin²(q/2)] on the registered internal
momentum mesh. They concern the full straight-path
fiber determinant.

| Mesh side | q=1/8 | q=1/16 | q=1/32 | q=1/64 |
|---:|---:|---:|---:|---:|
| 2 | -1.35619750 | -1.36241113 | -1.36397508 | -1.36436673 |
| 4 | -1.13373831 | -1.13866325 | -1.13990228 | -1.14021253 |
| 6 | -1.13103927 | -1.13596663 | -1.13720627 | -1.13751667 |
| 8 | -1.13099309 | -1.13592174 | -1.13716171 | -1.13747219 |
| 12 | -1.13099225 | -1.13592100 | | |
| 16 | -1.13099225 | -1.13592100 | | |

Meshes 12 and 16 differ by below 2e-10 at the two
stretch momenta. The finite momentum extrapolation
suggests a full response near -1.1376. The omitted
thermodynamic tail and external momentum extrapolation
lack certified bounds here. R490 targets formal
differentiation of these same finite-mesh expressions.

The core launcher exited with a scope error in its
release handler after all three acquisitions completed.
The claims were released and the handler fixed before
the stretch launch. The arithmetic was left unchanged.
