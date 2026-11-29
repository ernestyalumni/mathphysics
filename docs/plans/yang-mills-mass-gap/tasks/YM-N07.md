# YM-N07 — The glueball and torelon bands at every lattice momentum

Tier T2 · Workstream B/C · Depends on: YM-N06 (spectral lower bound) · Review: T2

## Why

The conclusion of YM-N06 that no seed exists at n = 4 or 6 in the scaling window rests on an estimate: the glueball at every momentum of the (2n)³ torus is assumed to follow the free lattice dispersion relation. At n = 4, β = 2.0 the 512 momentum states give 85 times the zero-momentum term, so the assumption carries the conclusion.

## What

Measure the correlators of the plaquette operator at every lattice momentum and of the torelon at every transverse momentum, on (2n)³ × 16 for n = 4, 6, 8. Effective masses bound the lowest energy of each momentum sector from above, so the sum of e^{−nE} over the measured sectors is a lower estimate of the excited trace s_n with no dispersion assumption. Compare with the free-dispersion sum.

## Acceptance

- The pre-registration in `notes/YM-N07-dispersion.md` is committed before any file of the run is analyzed.
- `dispersion_scan` at zero momentum reproduces `torelon_scan` followed by `glueball_fit` on the same seed (same effective masses and errors to the printed digits); the note records the check.
- Sums are reported with both effective masses E_0 and E_1 and with the fallback rule fixed in the note; the note states which classes fell back.

## Rules

- Monte Carlo certifies nothing.
- States not reached by the two operators only raise s_n.
- The two new programs are examples; no existing file of `Rust/lattice-gauge` is changed.
