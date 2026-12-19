# YM-N27 — does the 1/45 crossover of the spectral estimate of kappa move toward the continuum?

Design and validation: Claude Opus 5.5 subagent (`claude-opus55-n27`). Production and reduction: acting PI. Builds on YM-N25 and YM-N26 (instrument, procedure, the crossover at beta = 2.3235 and the regulator point (c)). Registration `ledger/evidence/YM-N27/registration.md`; note `notes/YM-N27-crossover-regulator.md`.

## Packet

With the N25/N26 instrument (`dispersion_scan ... epp`, `dispersion_fit kappa`):
- (d) beta = 2.4108, n = 9 (18^3 x 36, x ~ 2.31): with N26 (c) at n = 8 (x ~ 2.05), it brackets the 1/45 crossover at the finer coupling.
- (e) a third regulator at x ~ 2.05 on a finer lattice, n = 10 (20^3 x 40), at the beta where a sqrt(sigma) ~ 0.205, taken from the program's string-tension records or the literature, with its source and uncertainty.
- Budget: at most about 8 GPU-hours on the RTX 3060 and RTX 3070, wall time at most about 4 h; desktop at most 4 streams, laptop 3; (d) has priority.
- Registered: the crossover at beta = 2.4108 (x*_M0 and x*_MA for 1/45, from (c) and (d)); the regulator trend at x ~ 2.05 over three couplings, with a rule fixed in advance and the comparison at equal physical time; predictions.
- CPU validation registered before running (synthetic streams at L = 18 and 20, stream path against `predict`, the free-boson check); a brief for the blind second reducer (Grok 4.7).

## State

December 19, 09:53 UTC: registration committed (c81d69882) before any N27 stream. Design: (d) and (e) at beta = 2.4752 (scale rule of YM-N08, a sqrt(sigma) = 0.2050); seven streams x 12,600 s = 7.0 GPU-hours (d: d1, l1; e: d2-d4, l2, l3); comparisons at the common physical time tau0 = 0.683/sqrt(sigma) by interpolating ln kappa in t inside the jackknife (new sixth argument of `kappa`), verdicts by a new `trend` mode. Validation X0-X10 passed (addendum A; one X4 value of 24 at one unit of the tenth printed decimal, read as a pass in A3, for the PI to confirm). From existing data: kappa at tau0 at N26 (c) is 0.0320 +- 0.0018 (M0), 0.0399 +- 0.0022 (MA), against N25's 0.0391, 0.0477: z = -3.42, -2.99 (descriptive). Next: Grok's reducer from the brief, frozen before any N27 stream is read; then production by the PI (registration section 10).

December 19, 13:40 UTC: done. (d) ESTIMATE_BELOW; (e) STRADDLES (predicted ABOVE); x* at beta 2.4108 (tau0) 2.138 +- 0.014 (M0), 2.173 +- 0.014 (MA); shift DOWN (z -4.6, -5.0); kappa at x 2.05 DOWN toward the continuum (z -4.4, -4.2); line in a^2 gives kappa_0 = 0.0226 +- 0.0028 (M0). Desktop streams stopped early by the session supervisor (addendum B).

December 19, 19:05 UTC: supplement S done (addendum C). Replication passes (all |z| <= 0.7); x*(tau0) 2.130 +- 0.009 (M0), 2.172 +- 0.007 (MA); shift and regulator DOWN in the supplement alone; Mac mini CPU streams agree with both GPUs within 1.6 sigma.
