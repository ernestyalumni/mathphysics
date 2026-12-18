# YM-N26 — the 1/45 crossover of the spectral estimate of kappa in physical length, and one regulator check

Design and validation: Claude Opus 5.5 subagent (`claude-opus55-n26`). Production and reduction: acting PI. Builds on YM-N25 (instrument and procedure). Registration `ledger/evidence/YM-N26/registration.md`; note `notes/YM-N26-kappa-crossover.md`.

## Packet

With the N25 instrument (`dispersion_scan ... epp`, `dispersion_fit kappa`), generalized to the side n and the box 2n:
- (a) beta = 2.3235, n = 7 (14^3 torus, x ~ 2.39); (b) beta = 2.3235, n = 8 (16^3, x ~ 2.73); (c) beta = 2.4108, n = 8 (16^3, x ~ 2.05, the G8 regulator) as a lattice-spacing check of N25's n = 6 value.
- Budget: at most about 8 GPU-hours on the RTX 3060 and RTX 3070, wall time at most about 4 h.
- Registered crossover x* for 1/45 (M0 and MA; 1/80 descriptive) by log-linear interpolation in x, and a regulator rule fixed in advance.
- CPU validation; a brief for the blind second reducer (Grok 4.7).

## State

December 18, 23:45 UTC: registration committed (9c49a95e3) before any N26 stream; validation W0-W9 passed (addendum A); brief for Grok written. Next: Grok's reducer, then production by the PI (7.0 GPU-hours, registration section 9).
