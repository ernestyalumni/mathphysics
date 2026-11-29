# YM-N06 — Conditional spectral evaluation for the short-side cost

Tier T2 · Workstream B/C · Depends on: YM-F03 (short-side recurrence), YM-N05 (glueball and torelon tools) · Review: T2

## Why

The seed of the short-side recurrence is κ_β(n) ≤ 1/80. The direct measurement of κ_β(4) by integrating plaquette differences (YM-F03) has errors of 0.06 to 0.11 after ten GPU pairs. That error is set by the volume and not by κ, so more pairs do not resolve the threshold at n = 4, and n = 8 is out of reach.

## What

κ(n) is a function of the spectrum of the transfer operator in the short direction on the spatial torus (2n)³. Certified upper bounds on selected excitation energies can yield a lower bound on κ(n); finite-period fitted energies and statistical offsets cannot. Measure the torelon and 0++ glueball energies on (2n)³ × 16 for n = 4, 6, 8 at couplings on both sides of the expected threshold and report the resulting conditional spectral-formula evaluation, clearly separating it from a certified bound.

## Acceptance

- The pre-registration in `notes/YM-N06-spectral-seed.md` is committed before any stream is analyzed.
- Energies come from `glueball_fit` with the windows fixed in that note; every printed window is reported.
- The note states the conditional bound as a necessary condition for the seed only under its certification premises and never as evidence that the seed holds.
- Sampled coupling ranges and exploratory status of all crossings are explicit; no crossing implies seed existence and no sampled non-crossing implies nonexistence.
- Production uncertainty is not claimed without raw paired streams and justified block/correlation information. Historical outputs are not regenerated or reinterpreted as certified bounds.

## Rules

- Monte Carlo certifies nothing.
- States left out weaken a truncated lower sum; an estimate that adds states by a dispersion assumption is labeled as an exploratory model.
- A finite-period effective mass is not called an energy upper bound; the exact periodic one-state counterexample remains a regression.
