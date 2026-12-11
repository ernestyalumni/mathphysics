# YM-N16 — registered design: the one-layer deconfinement window of Borgs and Seiler as a test

Registered on December 11, 2026, before any run, by the coordinating session (tracker name `claude-fable52-pi`, Claude Opus 5.5). Packet: [tasks/YM-N16.md](../../../tasks/YM-N16.md). Launched under the standing rule of December 11 (measurements need no permission; `06-AGENT-PROTOCOL.md`, Section 9).

## The theorem tested

[YM-R123](../../../notes/YM-R123-borgs-seiler-1983.md), Sections 2 and 5: for $SU(2)$ with Wilson's action, one time layer and three space dimensions, Borgs and Seiler (1983) prove confinement (exponential decay of Polyakov-loop correlations) for $J_E<(3-\frac16)^{-1}=\frac6{17}$, irrespective of the spatial coupling (their (II.55)), and long-range order of the Polyakov loops in the thermodynamic limit for $J_E\ge I(3)=0.5054620197$, for every spatial coupling (Corollary III.5). Their action is $J\operatorname{Re}\operatorname{tr}U_p$; the program's is $\beta\,\frac12\operatorname{tr}U_p$, so $\beta=2J$. With isotropic couplings the transition therefore lies in
$$0.70588\le\beta_c\le1.01092 .$$

## What the test does and does not check

It checks the normalization map $\beta=2J$ used in YM-R123, the shared $SU(2)$ primitives of the crate `Rust/lattice-gauge` (quaternion product, trace, Haar measure, Philox streams), the implementation of the Wilson action on the periodic cubical complex with a side of length one, and the reading of the theorem. It does **not** check the production sampler (the checkerboard heat bath of `src/wilson.rs`), which requires every side to be even and at least two: with one time layer each spatial link appears twice in its temporal plaquette, the local action is not linear in it, and the heat bath does not apply. A new Metropolis sampler is therefore used, in `Rust/lattice-gauge/examples/one_layer.rs`.

## Model and algorithm

- Lattice $L^3\times1$, periodic, $L\in\{8,12,16\}$; action $S=\beta\sum_p(1-\frac12\operatorname{tr}U_p)$ over all $6L^3$ plaquettes of the periodic cubical complex ($3L^3$ spatial, $3L^3$ temporal; a temporal plaquette contains its spatial link twice, and each spatial link lies in one temporal plaquette).
- Metropolis: proposal $U\mapsto RU$ with $R=(\cos\theta,\sin\theta\,\mathbf n)$, $\mathbf n$ uniform on the sphere and $\theta$ uniform on $[-\epsilon,\epsilon]$ (a symmetric proposal); the change of action is computed by evaluating every plaquette that contains the link, with every occurrence of the link replaced. Three hits per link per sweep, links in lexicographic order. $\epsilon$ is adapted during thermalization toward an acceptance of one half and then fixed.
- Hot start (Haar links), 2,000 thermalization sweeps, 20,000 measurement sweeps, a measurement after every sweep. Streams: `Stream::new(seed, sweep, link, replica)` with a seed fixed by $(L,\beta)$.
- $\beta$ grid: $0.600,0.625,\dots,1.200$ (25 values), for each $L$; 75 independent chains.

## Observables and reduction

- $M=L^{-3}\sum_x\frac12\operatorname{tr}U_0(x)$, the one-layer Polyakov loop averaged over space; the averages of $\frac12\operatorname{tr}U_p$ over spatial and over temporal plaquettes.
- Binder cumulant $U_4=1-\langle M^4\rangle/(3\langle M^2\rangle^2)$; susceptibility $\chi=L^3(\langle M^2\rangle-\langle|M|\rangle^2)$; $\langle|M|\rangle$.
- Errors: jackknife over 20 blocks of 1,000 sweeps.
- Crossing: for $(L_1,L_2)=(8,12)$ and $(12,16)$, $D(\beta)=U_4(L_2,\beta)-U_4(L_1,\beta)$; $\beta_\times$ is the zero of the linear interpolation of $D$ between the two consecutive grid points where $D$ changes sign from negative to positive in increasing $\beta$. If there are several such changes, all are reported, and the one nearest the maximum of $\chi(L_2,\cdot)$ is used. Its error is the jackknife error of the same construction.
- The time series of $M$ are kept outside the repository for an independent reduction by another model family.

## Decision rule

**Pass** if all of the following hold; otherwise **fail**, and the code is not used again before the error is found.

- (C) Both crossings $\beta_\times(8,12)$ and $\beta_\times(12,16)$ lie in $[0.70588,1.01092]$.
- (S1) At $\beta=0.600$, for each $L$ and for spatial and temporal plaquettes separately, the plaquette average is within $0.01$ of the leading strong-coupling value $I_2(\beta)/I_1(\beta)$.
- (S2) At $\beta=0.600$ (inside the rigorous confined region), $U_4(16)<0.2$.
- (S3) At $\beta=1.200$ (inside the rigorous ordered region), $U_4(16)>0.6$.

## Predictions

1. (C), (S1), (S2), (S3) hold: the theorem, and the strong-coupling expansion.
2. A guess from memory, with low confidence and outside the decision: $\beta_c$ near $0.87$.
3. Outside the decision: the maximum of $\chi$ grows with $L$, roughly like $L^2$ (the transition is expected in the universality class of the three-dimensional Ising model).
