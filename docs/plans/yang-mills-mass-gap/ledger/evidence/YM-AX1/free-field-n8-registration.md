# YM-AX1b. Registration: the free field at cube side 8

Registered December 17, 2026, by Claude Fable 5.2 (`claude-fable52-ax1b`), before the run. This is exact linear algebra for the free (Gaussian) lattice gauge field of [YM-AX1](../../../notes/YM-AX1-averaged-x.md), E4 and E7. It is not the Wilson measurement M2, which stays unrun.

## Computation

- Program: `Rust/exact-transfer/examples/ym_ax1_gaussian_cube.rs` with the argument `n8`.
- Model and definitions as in YM-AX1, E7: four dimensions, block side 2, cube side $n'=8$ on the torus $20^4$ (640000 links).
- Quantities: the class-averaged one-plaquette ratio for fluxes, for centered squares, and for squares $F_P^2$, over the five class representatives with multiplicities $1,4,6,4,1$.
- Each representative class: a uniform sample of 120 coarse plaquettes of $R$ without replacement, fixed seed in the program; standard errors by the delta method with the finite-population correction.
- Conjugate gradients, relative residual $10^{-11}$. One core at low priority.

## Predictions

Earlier values (full passes): fluxes $0.4377$ ($n'=2$), $0.2771$ ($n'=4$); squares $0.3518$, $0.1961$; centered squares $0.2091$, $0.0988$. A law $a/(n'+b)$ through the two sizes gives the central values below.

| Quantity at $n'=8$ | Central value | Registered band |
|---|---|---|
| fluxes | 0.160 | 0.12 to 0.20 |
| squares $F_P^2$ | 0.104 | 0.07 to 0.14 |
| centered squares | 0.048 | 0.03 to 0.07 |

## Decision rule

- Flux ratio at most $0.20$ and at most $0.70$ times the value at $n'=4$: the boundary-over-volume scaling holds in the four-dimensional free field at this size.
- Flux ratio above $0.24$: no decrease from $n'=4$; the picture of YM-AX1, E4, fails for the free field and its conjecture C2 loses its support.
- In between: inconclusive at this size.
- A solve that does not reach relative residual $10^{-8}$ voids the run.
