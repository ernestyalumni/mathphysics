# YM-NA1: registration. Block energies of flowed window tests, a one-sided test of statement (N) on the Wilson law

Claude Opus 5.5 (`claude-opus55-na1`), December 21, 2026. Branch from master 087cfdb1a. Committed before any production run. Section 9 lists everything that was computed before this text.

**Change of target.** The assignment asked for the conditional correlation of corner-touching blocks (Q_B of YM-R552opt). Before registration the acting PI withdrew that target: by YM-CROSS (tracker item 13) the pair gates degenerate at block-boundary crossings for any law that is Gaussian at short distances, so the measurement would only rediscover an ultraviolet effect. The new target is statement (N) of YM-CMV7root. No pair data for SU(2) were taken.

## 1. The question and its exact relation to (N)

**(N), from YM-CMV7root Section 4.6.** As the window grows, no gauge-invariant [0,1]-valued tests u_J, supported in the window of J blocks per side, have Var(u_J) -> 1/4 and block energy E_J(u_J) -> 0. Equivalently, there are omega > 0 and theta < 1 such that for every J, in the ordered limits of that note,

    omega Var(u) - E_J(u) <= theta omega/4   for all tests u of the window.            (1)

Here E_J(u) = n^-4 sum_z E Var(u | links in the box of radius J blocks, outside V_z), over all translates z of a cube V_z of side n sites.

**What one measured test proves.** Fix a law, J and a test u, and put V = 4 Var(u), e = 4 E_J(u).

- *(F1)* If V > theta, then (1) fails for every omega > e/(V - theta). This is arithmetic. Put Omega_u(theta) = e/(V - theta).
- *(F2)* If the law is mixing in one phase and u is a fixed bounded local test, then (1) for all J implies omega c*(theta) <= R(u), with R(u) = E_J(u)/Var(u) and c*(theta) >= (2/pi)(1 - theta)^2. This is Step 3 of Theorem 4.2 of YM-CMV7root (normalized sums of separated copies of u, passed through a profile) applied to u in place of an evolved template. Label: **conjectured**, as that theorem is.

So every measured R(u) is an upper limit on the constant omega that (N) can have for this law at this block side. It is never a lower limit.

**What a finite set of windows and tests can and cannot say.**

1. (N) fails for the law if and only if, for every theta < 1, the infimum of Omega_u(theta) over **all** tests tends to zero along J. We evaluate a finite class T_J (Section 4), so min over T_J is an upper bound of that infimum.
2. *Falling* of the minimum over T_J on the accessible windows is evidence against (N) for this class. It is not a refutation: a finite sequence has no limit. It does exclude explicit pairs (omega, theta) by (F1).
3. *Leveling off* is only consistent with (N). Slower tests outside T_J are not excluded. The words "supports (N)" will not be used.
4. The law is the Wilson law at a finite lattice spacing on a finite torus, a proxy. (N) is about the native output law in ordered limits. Neither implication between the two is claimed.

**The energy is exact on the proxy.** The Wilson law is a nearest-neighbor Markov field. For J >= 3 every cube that meets the support of u lies, with its neighbors, inside the box of radius J blocks. Then conditioning on the box outside V_z equals conditioning on all links outside V_z, so

    E_J(u) = n^-4 sum_z E Var(u | all links outside V_z) = n^-4 sum_z E (u - u_z)^2 / 2,           (2)

where u_z is u after the links based in V_z are redrawn from their conditional law. The original configuration is an equilibrium draw, so u and u_z are exchangeable given the outside. All registered windows have J >= 3.

## 2. Laws, geometry and cell sizes

Links belong to their base site. Block V_z = z + [0, n)^4. The window is W^4 sites, W = J n, at a uniformly random translate in a periodic lattice of side L >= W + 2n.

Lattice spacings follow the program's scale rule (YM-N08 design line 5: Teper, hep-th/9812187, Table 10, interpolated linearly in the logarithm): a sqrt(sigma) = 0.3417 at beta = 2.3235 and 0.1709 at beta = 2.5275.

| Group | Law | beta | n | block side ell sqrt(sigma) | L | W | J | W sqrt(sigma) |
|---|---|---|---|---|---|---|---|---|
| A | SU(2) | 2.3235 | 2 | 0.683 | 24 | 8, 12, 16 | 4, 6, 8 | 2.73, 4.10, 5.47 |
| B | SU(2) | 2.5275 | 4 | 0.683 | 32 | 12, 16, 24 | 3, 4, 6 | 2.05, 2.73, 4.10 |
| U | U(1) | 2.0 | 2 | none | 24 | 8, 12, 16 | 4, 6, 8 | none |
| S | SU(2) | 1.0 | 2 | strong coupling | 24 | 8, 12, 16 | 4, 6, 8 | none |

**Why these sizes.**

- A and B have the same physical block side and share J = 4 and 6, so they compare two regulators (factor two in a) at fixed physical geometry.
- The windows must exceed the correlation length to distinguish a gap from a photon. With a lightest glueball mass near 3.5 sqrt(sigma) (from memory, unverified; used only to choose sizes), the windows of A span about 10 to 19 correlation lengths and the block about 2.4.
- A massless law falls at every size, so the U(1) group shows whether the instrument would see a soft mode in the same J range. U(1) at beta = 2.0 lies deep in the Coulomb phase (transition near 1.01, from memory, unverified; the Coulomb-side values quoted in YM-NONAB, Section 1, are at beta 1.10). A coupling away from the transition is chosen so that monopoles do not add short-range noise to the control.

## 3. Observables

**Flow.** Inside the open window only: repeat U <- unit(U + eps S^+) for all links with both ends in the window, where S is the sum of the staples whose links all lie in the window, eps = 0.25, all links updated at once. For weak fields one step is a heat-kernel step of time t_1 = eps/(1 + 6 eps) = 0.1. The number of steps is round(R_f^2/(8 t_1)) for the four radii R_f = W/6, W/4, W/3, 5W/12 (levels 0 to 3): 2, 5, 9, 14 steps at W = 8; 5, 11, 20, 31 at W = 12; 9, 20, 36, 56 at W = 16; 20, 45, 80, 125 at W = 24.

*Why the radius grows with W.* Sums of short-distance energy densities have most of their variance at the cutoff and never look slow, even in Maxwell theory. The field must be smoothed over a fixed fraction of the window before it is squared.

**Energy density.** e(x) = sum over mu < nu of 1 - (1/2) tr of the flowed plaquette based at x, if it lies in the window.

**Weights** (phase_m = pi (x_m + 1/2)/W): center (one on the central 2^4 sites), broad (product of sin^2 phase_m), and momentum (broad times cos phase_m, four components m, pooled as equivalent tests). Four levels times three weights give twelve families, and three widths give 36 ramps.

Every X = sum_x w(x) e(x) is a gauge-invariant bounded function of links inside the window, so an affine image lies in the class of (1).

**Ramps.** u = clamp(1/2 + (X - m)/(2 w s), 0, 1), with m and s the median and the standard deviation on the training half, w in {1, 1/2, 1/4}. These are the thresholded tests.

## 4. Estimators

- *Cubes.* For each configuration C = 16 cubes are drawn independently from q(z) = 0.05 uniform + 0.95 product of Gaussians (width W/5 around the centered cube, normalized over the coordinates 1 - n, ..., W - 1 for which the cube meets the window). Then E_J(u) = n^-4 times the mean of (u - u_z)^2/(2 q(z)) is unbiased for (2), up to the length of the inner chain.
- *Inner chain.* 20 composites for n = 2 and 40 for n = 4; one composite is a heat-bath sweep and two over-relaxation sweeps over the links based in V_z. It starts from the equilibrium configuration. A short chain gives a value that is too **small**, the dangerous direction. Runs with W <= 12 also record the observables at half the length.
- *Outer chain.* Cold start, 500 updates (1000 in group B), then 5 updates between configurations (10 in group B); one update is a heat-bath sweep and four over-relaxation sweeps.
- *V, E, R and Omega* are defined as in `BRIEF-second-reducer.md`, which is part of this registration.

## 5. Reduction

1. **Sample splitting** removes the bias from choosing the best of many tests. On one half of the configurations choose the linear family with the smallest R, and among the ramps with V >= 0.6 the one with the smallest Omega(1/2); evaluate the choice on the other half; exchange the halves; average the two logarithms.
2. **Errors.** Delete-one jackknife with 25 blocks of consecutive configurations per half. The errors of the two halves are added linearly and divided by two, which is conservative. If the integrated autocorrelation time of a selected observable exceeds a quarter of a jackknife block, use the largest number of blocks for which this does not happen; with fewer than 10 blocks the run is inconclusive.
3. **Upper confidence limit:** exp(ln R + 3 s), and the same for Omega.
4. **Exponent:** for windows J and 2J of one group, alpha = -[ln R(2J) - ln R(J)]/ln 2, errors in quadrature. The pairs are J = 4, 8 in A, U and S, and J = 3, 6 in B.
5. The primary statistic is R. Omega(1/2) is secondary and is reported with the same exponent.

Program: `reduce.rs` in this directory. A second reducer of another model family works from the brief alone.

## 6. Decision rule

**Class of a group:** FALLING if alpha - 3 s > 1. LEVEL if alpha + 3 s < 1. UNDECIDED otherwise. A massless law has alpha near 2 at large J; a law with block energy proportional to the variance has alpha = 0.

**Validity.** The instrument is valid only if U is FALLING and S is LEVEL. Otherwise the verdict is INSTRUMENT INSENSITIVE and nothing is said about SU(2).

**Verdict on SU(2),** if the instrument is valid:

- **COUNTS AGAINST (N), for this class,** if A and B are both FALLING.
- **NO EVIDENCE AGAINST (N), for this class,** if A and B are both LEVEL. This says nothing about whether (N) holds.
- **UNDECIDED** otherwise.

**Always reported:** for each window the excluded constants, omega > exp(ln Omega + 3 s) at theta = 1/2 by (F1), and omega c*(theta) > exp(ln R + 3 s) by (F2).

**Checks that void a run:** the file is incomplete; an observable has mean weighted change (u_z - u)/q different from zero by more than 4.5 standard errors; or E at full inner length exceeds E at half length by more than 5 percent and by more than 3 standard errors for a linear test at n of that run. In the last case the runs with that n are repeated with twice the inner length and new seeds.

## 7. Controls

| Control | Expected |
|---|---|
| U(1), Coulomb phase (group U) | FALLING |
| SU(2) at beta = 1.0 (group S) | LEVEL |
| Haar null, beta = 0, no flow | **exact:** R = 1 + 2/n for every weight. Plaquette traces are pairwise uncorrelated with equal variance, and E Var(X given the outside of V_z) keeps exactly the plaquettes with a link based in V_z. Their base sites are x, x + mu, x + nu, and the number of cubes that contain at least one of them is 3 n^4 - 2 n^3 (n - 1) |
| Haar, any test | R >= 1: the Efron-Stein inequality for each partition into cubes, averaged over its n^4 translates |

The Haar null replaces the null of the assignment (vanishing correlations): in the new design the exact statement is a value of R.

## 8. Operations

**Code.** `Rust/lattice-gauge/cuda/na1_window.cu` (one source, compiled by nvcc for the GPU or by g++ for the CPU checks), host program `Rust/lattice-gauge/examples/ym_na1_window.rs`, feature `na1`.

**Seeds.** Band 7310000000 to 7310000999. No eight-digit prefix 73100... followed by five digits occurs as an integer in `docs` or `Rust` of the 98 local and remote branches, nor in the text files of the private run folders and the coordination state (searched December 21). Each run uses its seed S for the outer chain and S + 1 for the cubes.

**Runs, in this order.**

| Order | Run | Configurations | Inner | Half check | Seed |
|---|---|---|---|---|---|
| 1 | U, W = 8 | 2000 | 20 | yes | 7310000100 |
| 2 | U, W = 12 | 2000 | 20 | yes | 7310000110 |
| 3 | U, W = 16 | 2000 | 20 | no | 7310000120 |
| 4 | A, W = 8 | 2000 | 20 | yes | 7310000200 |
| 5 | A, W = 12 | 2000 | 20 | yes | 7310000210 |
| 6 | A, W = 16 | 2000 | 20 | no | 7310000220 |
| 7 | B, W = 12 | 1000 | 40 | yes | 7310000300 |
| 8 | B, W = 16 | 1000 | 40 | no | 7310000310 |
| 9 | B, W = 24 | 400 | 40 | no | 7310000320 |
| 10 | S, W = 8 | 1000 | 20 | yes | 7310000400 |
| 11 | S, W = 12 | 1000 | 20 | yes | 7310000410 |
| 12 | S, W = 16 | 1000 | 20 | no | 7310000420 |

**Cost.** The flow dominates: 17 copies times 4 W^4 links times the largest number of steps (14, 31, 56, 125 for W = 8, 12, 16, 24). The total is about 3.2 x 10^12 link updates of the flow and 1.0 x 10^12 of the outer chain. At an assumed 4 x 10^8 per second that is 2.9 GPU-hours; at 2 x 10^8 it is 5.8. **The rate was not measured**, because this packet may not touch a GPU. The `bench` command gives it in seconds and must be run first.

**Rule for the budget.** If the bench predicts more than 6 GPU-hours in total, the number of configurations of runs 3, 6, 8, 9 and 12 is multiplied by one common factor (not below 1/2), rounded to a multiple of 100, before run 1 starts, and the change is recorded in an addendum. If that is not enough, group S is reduced to W = 8 and 16.

**Memory.** Device: at most about 2.1 GB (run 9). Host: index tables under 150 MB; the resident size with the CUDA runtime is expected below 0.5 GB and must be checked at the start of run 9.

## 9. What was computed before this registration

1. *Pair design, abandoned.* Exact Gaussian work on the pinned Maxwell pair (`Rust/exact-transfer/examples/ym_na1_maxwell.rs`) and an exact enumeration of block clusters (`ym_na1_clusters.rs`). They concern free fields only and are described in the note.
2. *Validation* of the sampler on the CPU (Section 10).
3. *Pilots* on the CPU at couplings that are not production points, with seeds 990000100 to 990000601: SU(2) at beta = 2.2 and U(1) at beta = 1.3 with n = 2, and Haar runs. They were used to choose the radii, the proposal, C, the numbers of configurations and the predictions. R after sample splitting, with its log error (300 configurations of 8 cubes for J = 3 and 4, 120 of 16 for J = 6; only the radii W/4 to 5W/12):

   | J | SU(2), beta = 2.2 | U(1), beta = 1.3 |
   |---|---|---|
   | 3 | 0.592 (0.20) | 1.052 (0.20) |
   | 4 | 0.597 (0.21) | 0.480 (0.14) |
   | 6 | 0.926 (0.19) | 0.289 (0.22) |
   | alpha from J = 3 to 6 | -0.65 +- 0.40 | 1.86 +- 0.42 |

   In SU(2) the smallest R sits at the smallest flow radius, in U(1) at the largest. The radius W/6 was therefore added to the class before this registration; it was not piloted. Growth of E_J from half to the full inner chain was compatible with zero in the pilots that recorded it.

   The Haar runs without flow gave R = 1.958, 1.935 and 2.066 (log errors 0.058, 0.037, 0.020) at n = 2, exact 2, and 1.427, 1.422 and 1.518 (0.040, 0.039, 0.019) at n = 4, exact 1.5.
4. The proposal of the first pilots (width W/4, half uniform) was replaced by the one in Section 4, because most of its cubes carried no energy.

No run at a production coupling was made, and no GPU was used.

## 10. Validation, CPU

`ym_na1_window validate` (output `validate-output.txt`): V1 the torus update equals `Lattice` of the crate, bit for bit in double precision; V2 the U(1) update equals `U1Lattice` within 1e-9 after one sweep of each kind; V3 exactly the links based in a cube move, the observables read only links inside the window, and they are gauge invariant; V4 repeated runs are identical, and single precision changes the energies by less than 1e-4; V5 the proposal is normalized and sampled correctly.

**V6, registered here and run after this commit:** Haar runs with new seeds 7310000900 (n = 2, W = 6, L = 10) and 7310000910 (n = 4, W = 4, L = 12), 3000 configurations each, flow levels 0 and 2. Pass if the three linear ratios without flow agree with 1 + 2/n within 3.5 jackknife errors and every ratio with flow exceeds 1 by more than 3 errors. A failure blocks production.

## 11. Predictions

Informed by the pilots. Ranges are for the primary statistic R and its exponent alpha.

| | Prediction | Confidence |
|---|---|---|
| P1 | V6 passes | 97 percent |
| P2 | U: R(J = 4) in [0.35, 0.65], R(J = 8) in [0.08, 0.25], alpha in [1.3, 2.2]; class FALLING | 80 percent for the class (the risk is an error above 0.2) |
| P3 | S: R >= 0.9 at every J; LEVEL | 95 percent |
| P4 | A: R in [0.3, 1.2] at every J, alpha in [-1, 0.6]; LEVEL | 85 percent |
| P5 | B: R in [0.25, 1.2] at every J, alpha in [-1, 0.9]; LEVEL | 65 percent (its smallest windows are only 2 / sqrt(sigma) wide, where the gluons are still partly perturbative) |
| P6 | A and B agree in R within a factor 1.5 at J = 4 and at J = 6 | 70 percent |
| P7 | In A the selected linear family has radius W/6 or W/4; in U it has radius W/3 or 5W/12 | 75 percent |
| P8 | Verdict NO EVIDENCE AGAINST (N) for this class | 55 percent |

The smallest upper limit on omega from A or B by (F2) at theta = 0 is expected near 0.5 to 0.8, a weak limit: at a block side of 0.68/sqrt(sigma) the blocks are longer than the expected correlation length.
