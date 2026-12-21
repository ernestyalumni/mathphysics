# YM-CMV7root. Registration of the small checks

Registered on December 21, 2026, before any code was written. Author: `claude-opus55-cmv7root`.

These checks test formulas of a paper argument on explicit models. They are not measurements of the Wilson law or of the native law. They run in Rust, standard library only, double precision, one core, `nice -n 19`, under a 0.5 GB address-space cap, without a GPU.

## The statements under test

**Profile function.** For 0 < kappa < 1 let psi be the odd solution of psi'' - g psi' + psi/kappa = 0 with psi(0) = 0 and psi'(0) = 1. Let h(kappa) be the first positive zero of psi', and put Theta(kappa) = P(|G| > h(kappa)) for a standard normal G. Let chi be 1/2 + psi(g)/(2 psi(h)) on |g| <= h, continued by the constants 0 and 1. The paper identity is

    Var chi(G) - kappa E|chi'(G)|^2 = Theta(kappa)/4.                              (I)

c*(theta) denotes the inverse function of Theta on (0, 1).

**Amplification.** Let x be a bounded local observable of a stationary mixing field, with variance sigma^2 and block energy e. Take N well separated copies x_i and u_N = chi(N^(-1/2) sum_i (x_i - mean)/sigma). Then Var u_N -> Var chi(G), and the block energy of u_N tends to E|chi'(G)|^2 e/sigma^2. So with kappa = e/(omega sigma^2) < 1,

    omega Var(u_N) - E(u_N) -> (omega/4) Theta(kappa).                             (II)

## T1. Profile function, two methods

- Method A: power series of psi, bisection for h, series or continued fraction for the normal tail.
- Method B: fourth-order Runge-Kutta for psi, composite Simpson quadrature for both sides of (I).
- Grid: kappa in {0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.95}.
- Predictions:
  - (a) h agrees between the methods to 1e-7, and (I) holds to 1e-7 in absolute terms.
  - (b) Theta decreases strictly in kappa.
  - (c) (1 - Theta)/sqrt(kappa) at kappa = 0.001 lies within 2 percent of sqrt(pi/2) = 1.25331.
  - (d) c*(theta) >= (2/pi)(1 - theta)^2 on the printed table theta in {0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99}.
- Decision rule: if (a) fails, the identity (I) is withdrawn until it is explained. (d) is only an observation; if it fails, the note does not state the bound.

## T2. Amplification on an exactly solvable reflection-positive chain

- Model: the infinite one-dimensional Ising chain, coupling b = 0.5, nearest-neighbor correlation lambda = tanh b. Updates are single-site heat baths. The block energy is E(u) = sum_z E Var(u | all other sites).
- Observable: x = spin at one site. Copies at sites iL with L = 16. N in {4, 16, 64, 256}.
- Exact evaluation by transfer matrices on the partial sums, with no sampling.
- omega in {2e, 5e} with e = E(x), so kappa = 1/2 and 1/5.
- Predictions:
  - (a) |omega Var(u_N) - E(u_N) - (omega/4) Theta(kappa)| <= 0.01 omega at N = 64 and <= 0.003 omega at N = 256.
  - (b) The exact spectral gap of the single-site dynamics, 1 - tanh(2b) (Glauber 1963, from memory), satisfies gap * Var(u_N) <= E(u_N) at every N.
- Decision rule: if (a) fails at N = 256 or (b) fails, the amplification step is re-examined before the note is submitted.

## T3. Gaussian controls in four dimensions

- Model: the infinite four-dimensional lattice Gaussian field with precision Qhat(p) = sum_mu 4 sin^2(p_mu/2) + m^2. Blocks are all translates of the cube [0, n)^4, with E(u) = n^-4 sum_z E Var(u | outside V_z).
- For the Fourier mode p, the ratio of block energy to variance is e(p) = Qhat(p) n^-4 v^dagger (Q_VV)^-1 v with v_y = exp(i p.y) on V.
- Cases: n = 2 and 3; m = 0 and m = 0.5; p = (2 pi/L) along one axis; L in {8, 16, 32, 64, 128, 256}.
- Printed: e(p), e(p)/|p|^2, and Theta(e(p)/omega) for omega in {0.1, 0.01}, set to 0 when e(p) >= omega.
- Predictions:
  - (a) m = 0, n = 2: e(p)/|p|^2 lies within 1 percent of 1/4 for L >= 64 (row sums of Q_VV are 4).
  - (b) m = 0: Theta(e(p)/omega) increases with L and exceeds 0.95 at L = 256 for omega = 0.1.
  - (c) m = 0.5: e(p) is at least 0.9 e(0) for every L, and e(0) > 0.05.
- Decision rule: if (b) fails, the claim that the massless field violates the root inequality for every defect below the trivial one is re-examined. The claim itself has a paper proof; this is a check of the constants.

## Addendum 1 (after run 1, before run 2)

- **Run 1 outcome.** T1 and T2 passed. **T3 (b) failed as registered.** At n = 3, m = 0, L = 256, omega = 0.1, Theta = 0.938, below the registered 0.95. At n = 2 it is 0.951. The registered number was set from the n = 2 slope 1/4; the n = 3 slope is 0.401. The failure stays recorded in `output-run1.txt`.
- **Diagnostic T3d.** Extend the massless cases to L = 512, 1024, 2048, 4096 (program argument `extended`). The small-kappa law of T1 gives 1 - Theta(e/omega) = sqrt(pi/2) |p| sqrt(slope/omega), to leading order.
- **Predictions for T3d.**
  - The ratio of 1 - Theta at successive L lies in [0.49, 0.51], for n = 2 and 3 and both omega, wherever 1 - Theta < 0.1.
  - Theta > 0.99 at L = 4096 for n = 3, omega = 0.1.
- **Decision rule.** If both hold, the miss is attributed to the registered threshold and the massless claim stands on its paper proof. Otherwise the claim is withdrawn until it is explained.

## What the checks do not test

They do not test the native hypotheses, the event-reveal lemma, the transfer CMV7a, or any statement about SU(2).
