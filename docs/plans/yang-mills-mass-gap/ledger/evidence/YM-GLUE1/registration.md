# YM-GLUE1 registration

Author: `claude-opus56-glue` (Claude Opus 5.6), December 22, 2026 (UTC). Written before the program exists and before any run.
Coupling b = 11949/5000 = 2.3898 unless stated. Program: `Rust/lattice-gauge/examples/ym_glue1.rs`. CPU only, at most two
threads, nice 19. All Monte Carlo numbers are **computed**, never used in a proof.

## Paper statements under test

- (IR) On (Z/P) x (Z/L)^3, phi(x) = (1/2) tr of the ordered product of the P links in the short direction, for p != 0:
  E(p) <|phi^(p)|^2> <= c_P = ((1 + 4/b)^P - 1)/4, with E(p) = sum_i 2(1 - cos p_i). For P = 2 also the sharper
  4/b^2 + 2u/b, u the mean half-trace of the plaquettes that contain the short direction.
- (Q) <phi^2> >= 1/4.
- (BLOCK) If the averaged influence R_V of a block V is below one, the transfer matrix has a gap at least log(1/R_V)/h on every
  torus into which V and its boundary links embed.
- (LOC) A finite certificate on a region that embeds in the period-P slab cannot imply a volume-uniform gap at a coupling
  where the slab has long-range order of phi.

## Check S (slabs)

Sequential single-link heat bath plus two overrelaxation sweeps. P = 2, 3, 4, 5, 6; L = 8, 12, 16 (P = 5 and 6 also L = 20 if the
run stays below ten minutes). Recorded: m = L^-3 sum phi, Q = <m^4>/<m^2>^2, <phi^2>, u, E(p)<|phi^(p)|^2> at the three smallest
axis momenta averaged, the plane-plane correlator of phi. Errors: 20 contiguous blocks, jackknife.

Predictions (public critical couplings 1.87348(2), 2.2991(2), 2.3726(45), 2.4265(30) for P = 2, 4, 5, 6; P = 3 from memory 2.177):
1. P = 2, 3, 4: Q decreases with L and is below 1.3 at L = 16. P = 5: Q(16) < 1.604 (the 3D Ising critical value, from memory).
   P = 6: Q(16) > 1.604 and increasing with L.
2. (IR) and (Q) hold at every P, L within three standard errors. A violation beyond three standard errors at two sizes refutes the lemma
   or the program, and stops the packet until it is explained.

Decision: the order statement is recorded for a given P only if Q at the largest L is below 1.604 by four standard errors and Q
decreases with L. Otherwise that P is reported as undecided by this run and the public value alone is cited.

## Check B (direct part of the block influence)

V = all links with both ends in [1,n]^4, exterior links pinned. Pins: flat (all 1), and independent Haar. For every boundary
link l: W_low(l) = max over the three basis tangents d at l of sum over links e of V that share a plaquette with l of
| b Cov(U_e, F_l . d) |, F_l the sum of the staples of l through V. This is a lower bound of the influence in the chordal metric (up to
sampling error), for the sum of linear test functions on links that no interior gauge transformation touches; for n >= 3 the test links
all lie in the faces, and those with an end at an interior site do not occur. R_low = sum_l W_low(l)/|V|. n = 2, 3, 4, 6.
Prediction: R_low = 18 b v/n (1 - 1/(6n)) roughly, with v near 0.10 for flat and near 0.20 for Haar pins; so R_low > 1 for n = 2, 3, 4 with
both pins, and at n = 6 for Haar pins.
Decision: a block size is reported as numerically excluded if R_low - 4 (standard error over three seeds) > 1 for one of the two pins.

## Check G (Gaussian test of BLOCK)

Real link field with energy (1/2)|dA|^2 + (mu^2/2)|A|^2. The influence is the l1 norm of the linear response, computed by a
Cholesky solve. For n = 1 (single link), 2, 3, 4 and mu^2 = 0.5, 1, 2, 4, 8, 16, 32: R_V and, if R_V < 1, log(1/R_V)/h with h the
largest time separation between a link of V and one of its boundary links. True gap: 2 cosh m - 2 = mu^2.
Prediction: log(1/R_V)/h <= m always. For mu = 0 (Maxwell, gapless) the influence is the l1 norm modulo gauge transformations at interior
sites: R_V >= 1 for n = 1, 2, 3, 4. One violation refutes (BLOCK).

## Before the registered runs

The program was built and tried once on `gauss`, on `slab 2 8` (400 readings) and on `box 2 flat` (5000 readings) to test it and to
time it. Check G is deterministic and that trial is its result. The parameters of the registered runs are in `run.sh`, with other seeds
for the slabs. No parameter is changed after this commit.

## Addition while checks S and B were running: scalar inequalities of the period-two and diagonal quotients

Exploratory hand-check scripts (not kept as evidence) suggested two paper theorems at b = 2.3898. The program
`Rust/lattice-gauge/examples/ym_glue1_scalar.rs` evaluates the scalar inputs of their proofs. k = 1/b.

- `green`: J(b) = integral over the Brillouin zone of 1/(b E_1 + (E_2 + E_3)/c), c = 2k + 4k^2, by the Bessel integral. Statement used:
  J(2.3898) < 1/4. Prediction .2364. Also the root of J = 1/4 and the thresholds of the period-P bound.
- `rate`: for theta_0 = (1/2) log 3 and every (u_s, u_t) in [0, .8975]^2 there are weights l >= 0, l_1 >= 1/10, with
  l_1/4 + l_s u_s^2/4 + l_t u_t^2/4 > B(l; u_s, u_t), B the upper bound of the note. Checked cell by cell: the left side at the lower corner of a
  cell against the right side at its upper corner (both sides are increasing). Prediction: passes, with least ratio near 1.01 at
  u_s = u_t = .55; fails for theta_0 = (1/2) log 2. Double precision, no interval arithmetic: **computed**.
- `fock`: random points on S^3; the Gram matrix of the corrected extension vectors minus its projection on the span of the reproducing
  kernels must be positive semidefinite for every zeta. Negative control: the same with the sign of one term reversed must fail.
- `moments P=2`: Monte Carlo test (exploratory) of the moment inequalities used: n >= u^2/4, s >= u/4, m >= 1/4, |E chi chi'| <= n,
  E chi^2 <= m, and E(p) g(p) <= c(zeta; u, m).

## Check D (diagonal quotient), added before its first run

Model on Z^4/<e_1 + e_2>, mode `diag`. The paper theorem states: E_s g(p) <= 1/b and E_3 g(p) <= 2/b + 4/b^2 for every nonzero momentum, <phi^2> >= 1/4 at every
coupling, and <mean^2> >= 1/4 - J = .0136 in the limit at b = 2.3898. Runs: N = L = 8, 12 at b = 2.3898 and N = L = 8 at b = .5, seeds 31 (Haar start) and 32
(unit start), 400 thermalization updates, 1000 readings every 2 updates. Prediction: all inequalities hold within three standard errors; Q < 1.1 at
b = 2.3898; Q near 3 at b = .5. A violation of an inequality refutes the theorem or the program.
