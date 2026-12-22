# YM-GLUE3 registration

Author: `claude-opus56-g3` (Claude Opus 5.6), December 22, 2026 (UTC). Committed before the registered runs. Programs: `Rust/lattice-gauge/examples/ym_glue3.rs`,
`Rust/lattice-gauge/cuda/block_influence.cu`. One RTX 3060, nice 19. Everything here is Monte Carlo: **computed**, never used in a proof.

## Quantity

V is the box of YM-GLUE1, section 8: all links with both ends in [1,n]^4, |V| = 4n^3(n-1). rho is the geodesic distance on SU(2) = S^3. For an exterior configuration z, an
exterior link l in dV and a unit tangent vector d at z_l let W(l,d;z) be the limit, as r -> 0, of 1/r times the Kantorovich distance modulo interior gauge
transformations (cost sum_e rho(U_e,(gU')_e)) between the laws of V with the exteriors z and exp(r d) z_l. The supremum over finite changes in W_V(l) of YM-GLUE1 equals the supremum
over z and d of W(l,d;z), by the triangle inequality along a geodesic. The quantity estimated is

    R(z) = |V|^(-1) sum_(l in dV) W(l;z),   W(l;z) the mean over three orthonormal directions d.

By the lattice symmetry its mean over the equilibrium law of z does not depend on the direction class of the links, so no maximum over directions is taken. R(z) <= R_V. Since the supremum over d is
larger than the mean over d (at most three times), an upper estimate of R(z) is not an upper estimate of R_V, and a lower estimate of R(z) is one of R_V.

z is drawn from the equilibrium law of a 16^4 torus (20^4 for n = 16), one box at a random place per configuration; consecutive configurations are 40 updates apart (one heat-bath and three over-relaxation
sweeps each), after 400 updates from a random start.

## Estimators

*Coupled chain.* The second copy is U' = exp(eps A) U to first order in eps. Each link is updated by the heat bath; its change follows a vector field on S^3 that transports the one-link law exactly. The radial part is the monotone map; the
part orthogonal to the staple minimizes the mean length of the field in its class. The map A -> A_new is linear. A gauge transformation of the second copy at the interior sites may be applied
at any time, because the heat bath commutes with gauge transformations and the cost only sees the orbit. For every random field A(U) made this way the first-order change of E f is
E(df.A), so A transports the law, and E inf_g sum_e |A_e + (Dg)_e| is an upper estimate of W at stationarity.

*Exploratory finding.* The stationary chain is unstable for n >= 6 at beta = 2.39: |A| grows exponentially with the number of sweeps, so the plain two-copy coupling gives no finite
estimate. Repair: E(A | U at the end point) is again an exact transport and is not longer. The heat bath is run backward from the end point (classes in reversed order), which gives independent histories with the same end point.

- **D_N**: mean of sum_e |A_e| for the average of A over N histories, after gauge relaxation. Upper estimate for every N; decreases with N.
- **U** (upper): sum over shells s of (N_s Q_s)^(1/2), Q_s the mean over end points of sum_(e in s) |E(A_e|U)|^2, estimated without bias by products of different histories. Shells: distance, relative direction, depth in the box. Pooled over
  links of a stratum and over exteriors before the square root. By Cauchy-Schwarz U >= mean of R. It uses a linear (least-squares) gauge.
- **L** (lower): sum over a packing of V by links without an end at an interior site and by plaquettes; the value is the mean change of a linear function of the link, or of (1/2) tr U_p, along A. Such a sum is gauge invariant and 1-Lipschitz for the cost, so L is
  a lower estimate of W. The packing and the signs come from one half of the end points and the values from the other half (then exchanged), so L has no positive bias. Noise lowers it.
- *Window t*: the perturbation acts during the last t sweeps before the end point. t = 16 is used for decisions; the comparison t = 8 shows the approach to the limit. A finite window means the first copy at time
  t after the change of the exterior, so both estimates refer to the limit t -> infinity only up to the remainder.

Strata: T, exterior links with one partner in V (24 n^2 (n-1) links), C, links that end on a face (8 n^3). Links are drawn without replacement in each stratum.

## What was seen before this commit (exploratory, seeds 1 and 11 to 14, not used below)

n = 6, 2.3898: U = 7.9 (t = 8), 9.4 (16), 10.4 (24); L = 2.8, 2.9 to 3.2 (more histories raise it), 3.0. n = 8: L = 2.07. n = 12, one exterior: L = 1.43 (t = 24, 64 histories), U = 7.4. n = 6: L = .72, 1.17, 1.64, 2.23 at beta = 1, 1.5, 1.8735, 2.177.
Two exteriors each: L = 3.67 and 2.36 (n = 4, 6; 2.2991), 4.39 and 2.80 (2.5115). So the sign of the main answer up to n = 12 is known at 2.3898; the registered runs measure it with errors, at three couplings, with the spread.

## Decision rules (window 16, errors over exteriors)

1. A cell (beta, n) is **above 1** if L - 4 se > 1, **below 1** if min(U, D_4) + 4 se < 1, otherwise **undecided**.
2. "The typical influence falls below 1 at a reachable n" is answered at each coupling: *yes* if a cell is below 1; *no, up to n_max* if all cells are above 1; *undecided from n on* otherwise.
3. Scaling. n_2(beta) is the side at which L crosses 2 (log-log interpolation; level 2.5 if 2 is not bracketed at all three couplings). N_c = 4, 5.3, 8 is the critical short side at beta = 2.2991, 2.3898, 2.5115. p is the least-squares exponent of
   n_2 ~ N_c^p, sigma its bootstrap error. *Physical length*: |p - 1| <= max(.15, 2 sigma). *Not*: p + 3 sigma < .75 or p - 3 sigma > 1.25. Otherwise undecided. This concerns the lower estimate, not the unknown point where R itself crosses 1.
4. Spread. Variance of L over exteriors minus the part explained by the sampling of links. Reported with the quantiles and the largest links.
5. Exterior from a slab: the influence is reported as different if |difference of L| > 3 combined errors, against the control slab16 (same program path) and the main cell.

## Controls (a failure stops the packet)

- transport and response self-tests: defect of the transport identities below 1e-4; GPU against CPU finite differences below 1e-4; pure gauge fields removed to 1e-3.
- Gaussian limit (flat exterior, beta = 1e8): chain estimate within 3 se of the exact 4.42857, 5.50555, 5.77601 for n = 2, 3, 4 (YM-GLUE1, output-gauss). L must lie below. n = 6 has no exact value; the ratio L/R is recorded.
- beta = 0: all estimates zero.
- beta = .02, n = 4: first order gives R = 18 beta 8/(9 pi)/n = .02546 and L = 18 beta/(4n) = .0225. L within 3 se + 5 percent; U and D not below R by more than 3 se.
- flat exterior at 2.3898: the partner part of L against the covariance values of YM-GLUE1: 2.167 (n = 2, within 2 percent) and 1.9225 (n = 3, within 3 se). This is an independent test of the whole linear response.
- deconfined, beta = 10: L > 1 at n = 4, 6, 8, 12 and L(12)/L(4) > .7.

## Predictions

- L: at 2.2991 3.6, 2.6, 1.9, 1.2 (n = 4, 6, 8, 12); at 2.3898 3.8, 3.0, 2.2, 1.5; at 2.5115 4.3, 3.2, 2.6, 1.8 and 1.4 at n = 16; at 1.8735 2.6, 1.6, 1.2, .8. So rule 2 gives "no, up to 12" at the three couplings and "undecided" at 1.8735 from n = 12 on.
- U at n = 12 between 5 and 8. No cell below 1.
- p between .3 and .8: the answer to 3 will be "not" or "undecided".
- Spread of R over exteriors, without link sampling: below 10 percent of the mean for n >= 6. Largest single link at most four times the median of its stratum.
- beta = 10: L between 4 and 6, nearly constant in n.
- slab4 within 10 percent of the confined value; slab2 higher by 5 to 20 percent.
- depth: L changes by less than 5 percent and U grows by more than 5 percent between the windows 16 and 40.

## Table format (`table.tsv`, tab separated, no header)

Rows `L`: tag, beta, n, exterior, window, stratum, site of the link (box = [1,n]^4), direction 0 to 3, number of partners, mean half-trace of the plaquettes that contain l and a link of V, least |S_e|/6 over the partners e, U of this link alone (noisy), D_4,
L, partner part of L; the last four are means over the three directions. Rows `S`: tag, beta, n, exterior, window, stratum, then `shell:N_s:Q_s` per link and direction. The seeds in `run.sh` with the exterior number reproduce every configuration.
R of an exterior is (24 n^2 (n-1) mean_T + 8 n^3 mean_C)/|V|. Files: `log.txt` (one line per exterior), `gauss.txt`, `selftest.txt`, `reduction.txt`.

## Correction 1 (before any data run)

The first start of the group `controls` was stopped after the cells gauss and zero: in `run.sh` the defaults preceded the arguments of the cell, and the program takes the first occurrence of a key, so the cell-specific windows, depths and numbers
of histories would have been ignored. The order is reversed; nothing else is changed. The table and the log of the stopped start were deleted; it contained only the cell beta = 0 (all zeros).

## Correction 2 (before any data run at nonzero beta)

The cell beta = .02 was stopped after six minutes without a reading: the rejection step of the heat bath accepts about one proposal in a hundred at such a small coupling. It is run with 8 histories and 16 end points instead of 32 and 64.
The groups are now `controls` (self-tests, gauss, zero; finished) and `linear` (strong, flat).

## Addendum A (after the main cells and the deconfined control were seen; before the runs below)

**The deconfined control failed.** At beta = 10 the window 16 gives L = 5.08, 4.17, 3.44, 2.36 and D_4 = 6.42, 6.09, 5.57, 4.17 at n = 4, 6, 8, 12. L > 1 holds, but L(12)/L(4) = .46 < .7. The failure stands. It stops the use of the n-dependence at window 16 for any
statement about scaling or about a crossing at larger n. Suspected cause: a window of t sweeps lets the perturbation spread only over a distance of order t^(1/2). For n larger than this, R at fixed t falls like 1/n in every phase, also without a gap. The statement L > 1 at n <= 16 is not weakened if L grows with t; this is tested here.

Runs (group `window` in run.sh), windows 16, 48, 96 at beta = 10 and 16, 48 at 2.5115 and 2.3898:

1. Gaussian limit (beta = 1e8, flat): chain estimate at n = 4, 6, 8, 12 after 400 sweeps. Prediction: between 5 and 6.5 at every n (a free massless field must have R >= 1 at every n).
2. beta = 10, n = 4, 8, 12, depth 96. Prediction: D and L grow with the window at n = 12 by more than 25 percent from 16 to 96, and by less than 5 percent at n = 4.
3. beta = 2.5115 and 2.3898, n = 12, depth 48. Prediction: L grows by 5 to 25 percent from window 16 to 48.

Rules. (a) The suspected cause is confirmed if at beta = 10 and window 96 both D(12)/D(4) > .7 and D(12) > 3. Otherwise the failure stays unexplained. (b) L at window 16 is accepted as a lower estimate of the stationary influence for rule 1 of the registration if in all these cells L does not decrease with the window by more than
three combined errors. (c) Rule 3 (scaling) is reported with its outcome at window 16, but its verdict is **not relied on** whatever the outcome of the runs here, because the control for it failed.
