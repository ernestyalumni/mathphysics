# YM-N35Cr-opus. Registered exact checks for the review of N35C

Reviewer session claude-opus55-n35crev, cross-family (Claude) review of
N35C at af93d6773. Registered before any code is written or run.
Standard-library Rust, one core, `nice -n 19`, well under 0.5 GB, no GPU.
Two examples in `Rust/exact-transfer/examples/`:
`ym_n35cr_pencil.rs` (checks C1, S2, S3, S4) and
`ym_n35cr_budget.rs` (checks H1, H2, H3, H4).

## C1. Finite-group realization of N35C Section 3 (exact, mod p)

Reference space: X = (2T)^2, 576 points, uniform probability. 2T is the
binary tetrahedral group (24 unit quaternions: the 8 signed axes and the
16 points (+-1/2)^4). Uniform measure is its Haar measure. Spatial graph:
one vertex with two self-links (chords x_1, x_2), one face with holonomy
the commutator x_1 x_2 x_1^{-1} x_2^{-1}. Temporal factor of N35C (1) with
d_t = 1 on each link, gauge average = exact conjugation average over 2T;
spatial factor of N35C with d_s = 1 on the face, half weight at each end:

    K(x,y) = (1/24) sum_g prod_e [1 + gamma + gamma x_e . (g y_e g^{-1})],
    h(x)   = 1 + (beta_s/2)(1 + Re(x_1 x_2 x_1^{-1} x_2^{-1})),
    T(x,y) = h(x) K(x,y) h(y).

Prediction (paper): K = v'^T A' v' with
v' = (1, x_{1,0}, x_{2,0}, x_{1,0} x_{2,0}, vec x_1 . vec x_2) and
A' = diag((1+g)^2, g(1+g), g(1+g), g^2, g^2/3), g = gamma, because the
tetrahedral rotation group acts irreducibly on R^3 and on the invariants
of R^3 (x) R^3. Basis v = h v' (dimension r = 5).

Couplings gamma = beta_s in {1/10, 1/2, 2}. Ring (P_elem, stride h, t) in
{(9,1,3), (12,1,4), (13,2,3)}; the last has an odd return arc of 7
elementary steps. Four fixed pins: (1,1), (i,j), (w,i), (w,w') with
w = (1+i+j+k)/2, w' = (1-i+j-k)/2. q0 in {1/2, 1/15}.
Arithmetic modulo p = 2^61 - 1 (all inputs are rationals with
denominators prime to p).

Gates (all must hold exactly, every fixture):

- E0. Direct K equals the predicted v'^T A' v' at all 576^2 pairs;
  K is symmetric and invariant under simultaneous conjugation by 2T.
- E1. Direct transfer powers T_l (composition with weight 1/576),
  l = 1..P_elem, equal v^T A_l v with A_l = A (S A)^{l-1},
  S = (1/576) sum v v^T.
- E2. At each pin, the operator kernel k_j(y,y') of K_j = L_j^* L_j on
  L^2(nu_b), built directly from the conditional probabilities of the
  normalized ring law, equals psi(y)^T B_j psi(y') with N35C (6) and the
  Section 7 elementary indices; G of (6) equals sum_y nu(y) psi psi^T.
- E3. Constant identities: (q0 G - G B G) c_F = 0, B_j G c_F = c_F, and
  G c_F = Z_b^{-1} S A_{P-th} v(b) (reciprocal-free).
- E4. Tr K_j and Tr K_j^2 direct equal Tr(B_j G) and Tr((B_j G)^2).
- Negative controls (each must FAIL E2 on at least one entry):
  N1 J_j with a_j h_j / Z_b^2 in place of a_j / h_j; N2 B_j with Z_b^2;
  N3 at stride 2, A_j (elementary j) in place of A_{jh}.

## S2-S4. Decisions on the small pencil (f64, this fixture, all 576 pins)

For each pin compute G, B_1, B_2 from (6) in f64, the top centered
eigenvalue lambda_c(b; q0) of M, and q*(b), the least q with
D_2 <= (1+q) D_1 for all terminal functions (generalized top eigenvalue
on the centered span; on the orthogonal complement the ratio is 1).

- S2 (pin transfer lemma of this review). For all ordered pin pairs,
  with kappa(b,b') = 2 osc_z [log T_1(b,z) - log T_1(b',z)]:
  1 + q*(b') <= exp(2 kappa)(1 + q*(b)) (tolerance 1e-9 relative).
  Prediction: no violation. Report the largest observed
  log((1+q*(b'))/(1+q*(b))) / (2 kappa).
- S3 (constant direction under relative enclosures). At the four fixed
  pins, use exact f64 G, B_j as the computed matrices and declared
  relative errors delta_G = delta_1 = delta_2 = delta in {1e-3, 1e-2}.
  eta_full: least eta passing N36b (1) on the full space.
  eta_cent: least eta passing N36b (1) restricted to the centered
  hyperplane {c : c^T Ghat c_F = 0}.
  Prediction: eta_full >= [(1+q0)/(1-delta) - 1/(1+delta)]/(1-delta) - q0
  (the constant direction), within 1e-9; eta_cent = 0 whenever
  2[q0 delta/(1+delta) + (1+q0) delta/(1-delta) + delta/(1+delta)]
  < q0 - lambda_c(b).
- S4 (Birkhoff diameter bound of this review). With sigma_h the largest
  log cross-ratio of the stride kernel T_h over X, predict for every pin
  lambda_c(b; q0) <= (1+q0)(e^{sigma_h} - 1)^2, and q*(b) consistent.
  Report sigma_1, sigma_h and the margins.

## H1-H4. Budget arithmetic (f64; analytic statements checked on grids)

- H1. For L in a log grid on [1e-6, 50]: 2(1 - sech(L/4)) <= (e^{L/2}-1)^2,
  and the two-point law with p = 1/(1+e^{L/2}) attains the left side
  (direct E(1 - sqrt r)^2, relative agreement 1e-12).
- H2. N35D corner, E = 9 temporal links, S = 3 faces, P in {9, 18},
  beta_t = beta_s in {1/10, 1/2, 1, 11949/5000}, d_t, d_s in 0..16.
  delta by N35C (2) and by the exact Poisson tail; L = -P log c;
  H_note = e^{L/2} - 1 and H_sech = sqrt(2(1 - sech(L/4))).
  Predictions: (d_t,d_s) = (1,1) and (2,1) fail H <= 1/20 under both
  bounds at every nonzero beta (agrees with N39b); at beta = 1/10, P = 9,
  (2,2) passes 1/20 with H_sech and fails it with H_note.
  Report the least common degree passing 1/20 and 1/200.
- H3. Normalized fundamental eigenvalue of the degree-d temporal factor
  p_d(gamma(1+tau)) from exact Haar moments: equals gamma/(4(1+gamma))
  at d = 1 and is <= d/(d+3) for all gamma (grid gamma in [0, 1e3]);
  Wilson ratio I_2(gamma)/I_1(gamma) for comparison.
- H4. Degree-one corner Birkhoff bound: a = beta_t/(4(1+beta_t)),
  e0 = 4(3a^4 + 4a^6), sigma <= 2 log((1+e0)/(1-e0)),
  lambda_c <= (1+q0)(e^sigma - 1)^2. Prediction: below 1/15 and 1/2
  for q0 = 1/15, 1/2 at every beta_t (limit a = 1/4 included).

No ordinary Wilson, physical-volume or continuum statement follows from
any of these checks.

## Addendum (registered after 376e7c032, before its code): stress test of Lemmas A-C

Purpose: the 2T^2 fixture has weak pin dependence, so S2 did not stress
Lemma B. New example `ym_n35cr_lemmas.rs` (standard library, f64, fixed
seeds, deterministic 64-bit LCG). Fixtures: state count n in {3,4,5,6};
random positive reference probability m (entries 0.2 + uniform);
symmetric kernel T_1(x,y) = exp(s g_xy), g symmetric with entries uniform
on [-1,1], s in {0.5, 1, 2, 4}; ring (P_elem, t) in {(6,3), (9,3), (9,4)},
stride 1; 50 seeds per (n, s). Composition with weights m. At each pin b,
build directly from the conditional law of (U_2, U_1, V) the forms
N_j = diag(nu) - sum_x mu_j(x) pi_x pi_x^T (so D_j(f) = f^T N_j f), and
compute q*(b) (generalized top eigenvalue of N_2 against N_1 on nu-centered
f, minus one), the centered top of K_1, and lambda_c(b; q0), q0 in {1/2, 1/15}.

Predictions (no violation beyond 1e-9 relative):

- B (sharp form): log(1+q*(b')) - log(1+q*(b)) <= kappa(b,b') for all
  ordered pin pairs, kappa = 2 osc_z[log T_1(b,z) - log T_1(b',z)].
  Report the largest ratio of the two sides (expected to exceed 0.05 on
  some fixture, so that the test is not vacuous).
- C: centered top of K_1 at every pin <= (e^Delta - 1)^2 and
  lambda_c(b; q0) <= (1+q0)(e^Delta - 1)^2, Delta the largest log cross-ratio
  of T_1.
- A: with a second kernel T~_1 = T_1 w, w symmetric, entries in [c0, 1],
  c0 in {0.5, 0.9, 0.99}, L = P_elem log(max w / min w):
  max_b q*_P(b) <= e^L (1 + max_b q*_Q(b)) - 1 and the same with P and Q
  exchanged. Report the largest ratio
  log((1+max q*_P)/(1+max q*_Q)) / L.
