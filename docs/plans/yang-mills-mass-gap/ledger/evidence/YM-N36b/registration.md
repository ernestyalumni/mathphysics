# YM-N36b registration. Reciprocal-normalized 8x8 prediction Gram and directed PSD cost

Dependencies: N35C (6)-(7) and the N35Cr review addendum, N35D (corner fundamental transfer),
N36 (exact modular Gram, evidence `ledger/evidence/YM-N36/`), N36b note. Registered before any
non-Haar data of this packet. Only code validation was run before this commit: the exact
agreement of the oracle's moment table with all 768 frozen N36 residues (three couplings, four
primes), and the Haar fixture. This is an implementation packet for the finite degree-one corner;
it makes no ordinary Wilson, continuum or physical-scale claim.

## 1. Quantities

Chord variables q1,q2,q3 in SU(2) (unit quaternions, Haar), features f_S of N35D (f_0 = 1,
f_S = 2 Re of the loop product, mask order), h(q) = prod_i (A + B Re q_i), A = 1 + beta/2,
B = beta/2, beta_s = beta_t = beta = n/d. Transfer T = h D_1 h with D_1 = sum_S a^{l_S} f_S f_S,
a = beta/(4(1+beta)), l = (0,4,4,6,4,6,6,6). Then S = int h^2 f f^T, C = diag(a^{l_S}),
A_l = C (S C)^{l-1} and T_l(x,y) = v(x)^T A_l v(y), v = h f.

Reduction used (exact, h > 0): with phi = f(b), c_l = A_l phi, g_l(y) = c_l . f(y), z = phi^T A_P phi,
  G' = int (g_{P-t}/g_t) h^2 f f^T,   J'_j = int (g_{t-j}/g_{P-t+j}) h^2 f f^T,   B'_j = A_j J'_j A_j,
and G = G'/(h(b)^2 z), B_j = Z_b B'_j = h(b)^2 z B'_j. Then G B G = G' B' G'/(h(b)^2 z) and
q0 G = q0 G'/(h(b)^2 z), so (7) and (1) hold for the primed matrices (G', B') with no further
factor. Erratum (found by the first non-Haar evaluation, before any result was recorded): the
first draft of this section and of the code carried a spurious factor z in B'_j (z = 1 at Haar,
so the Haar fixture could not detect it). The first non-Haar run was discarded (it gave full-space costs 9.56 to 2436 at beta = 1/10 and no
certificate up to 1e4 at beta = 1/2; its private copy was kept); the
`null_defect` column (B'_j G' c_F = c_F) was added to detect this class of error. Time data: (P,t) = (9,3) and (18,6),
stride one, j = 1,2 (denominators g_t, g_{P-t+1}, g_{P-t+2}).

## 2. Reciprocals, ranges, orders (registered)

- Reciprocal order n in {1,2,3,4} (Chebyshev residual of N35C (8), degree n-1 in x = g).
- Range order: coefficient-sum range [c_0 - 2 sum_{S>=1}|c_S|, c_0 + 2 sum_{S>=1}|c_S|] of the
  denominator g = c . f, since |f_S| <= 2 and f_0 = 1. The range must be positive (asserted).
  A zero tail gives the exact constant inverse and delta = 0 (Haar).
- Relative residual delta = 1/T_n(kappa), kappa = (a+b)/(b-a), applied to each of the three
  Gram integrals as delta_G, delta_1, delta_2. Polynomials are expanded in w = g - x0 (x0 the
  range midpoint) to avoid cancellation.
- Every integral is a contraction of the exact moment table int h^2 f_{s1}...f_{sr}
  (r <= 6): the integrand is polynomial of chord degree <= r + 2 = 8.

## 3. Exact moment table (CUDA kernel A and oracle)

- Registered multiset order: sorted tuples over features 1..7, length 0..6, ordered by length
  then lexicographically (1716 tuples). Constant features are dropped.
- Integer J = Lambda_c^3 (2d)^6 mu, Lambda_c = 1920 = 2^4 5!, from N35C (5) (each chord
  moment times Lambda_c is an integer when the chord degree is at most 8).
- Primes 2147483629, 2147483579, 2147483549 (all prime, all = 4 mod 5, so sqrt 5 exists).
  Their product exceeds 2 max|J| (checked in `compare`, ratio reported).
- CUDA: the 120 vertices of the 600-cell (a spherical 11-design) in F_p, with the 96 vertices
  from even permutations of (phi,1,1/phi,0)/2 with all signs, phi = (1+sqrt 5)/2 mod p. Triple
  product rule, equal weights 1/120^3, exact for chord degree <= 11. The sum of the integer
  weight prod (2d+n+n x0)^2 times the feature product is multiplied by Lambda_c^3 / 120^3 mod p.
- CPU oracle (`ym_n36b_oracle moments`): no quadrature; expands the feature product as an integer
  polynomial in the 12 coordinates and contracts with the exact Haar moments, in i128.
  Decision: all 3 x 1716 x 3 residues equal J mod p, and CRT (Garner) returns the oracle J exactly.

## 4. Nodal kernel B (CUDA double) and its comparison

For each (beta, P, pin, n) one job holds the numerator vector u = c_num, the centered denominator
vector w = c_den - x0 e0, and the polynomial coefficients for the three integrals. The kernel sums
over the 120^3 nodes weight * (u.f) * sum_m q_m (w.f)^m * h^2 * f_i f_j and the absolute sums, with
`-fmad=false` and a fixed reduction order. Decision: each entry lies in the interval enclosure of
the contraction widened by 1e-11 times the absolute sum (an a priori bound ~ (7000+400) 2^-53
= 8e-13 for the double sums). Both GPUs: output files byte-identical.

## 5. Directed cost

Interval arithmetic with exactly directed rounding (TwoSum and fused multiply-add error terms)
from the moment integers onward. For q0 on the ladder {1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 1/2, 9/10}:
  M(eta) = (q0+eta)(1-delta_G) G^ - G^ Bbar G^,
  Bbar = (1+q0)/(1-delta_1) B^_1 - 1/(1+delta_2) B^_2   (N36b (1)).
Certificate: interval LDL^T after positive diagonal scaling with all pivots positive. The reported
cost is rho = eta/q0 on the grid 0, 1e-16, 1e-15, ..., 1e4 refined to a factor 1.01 (None if no
pass up to 1e4). Both tests are registered and both are reported:
- `rho_full`: the full-space test above (the original registration; has a defect floor about
  q0 delta_G + (1+q0) delta_1 + delta_2 from the constant direction, N35Cr C2).
- `rho_centered` (addendum A1, registered before the non-Haar run, following N35Cr): the same M(eta)
  restricted to the hyperplane c . n = 0, n = S c_{P-t} (proportional to G c_F, exact, no
  reciprocal); basis e_i - (n_i/n_k) e_k with k the largest |n_k|.
Selected pins: the 8 center-sign triples (q_i = +-1, including the identity), the generic rational
triple (1,2,2,4)/5, (2,3,6,0)/7, (2,4,5,6)/9, and (i,j,k). Couplings 0, 1/10, 1/2. Orders 1..4.

## 6. Predictions (committed before the runs)

1. Moment residues: zero mismatches; CRT exact; the nodal kernel agrees with the contraction.
2. Haar (beta = 0): all deltas are exactly 0, G^ = identity, both costs are at the arithmetic floor
   (full rho <= 1e-13/q0, centered rho = 0).
3. Degree one is code validation only. By N35Cr Lemma C (conjectured, not reviewed by a second
   family) every degree-one N35D corner pin passes at q0 = 1/2. Therefore a failure of
   `rho_centered` at q0 = 1/2 or 0.9 for any beta, pin, order indicates a bug and stops the packet;
   passes are not evidence about the angle.
4. `rho_full` is at least about its floor, q0 delta_G + (1+q0) delta_1 + delta_2 divided by q0, and
   is dominated by delta_1 for small q0; `rho_centered` is below `rho_full` at every entry.
5. delta decreases geometrically with n: delta_{n+1}/delta_n <= 0.1 at beta = 1/2.

## 7. Pin cover

Attempted only if time allows: adaptive interval bisection of the pin feature box phi_S in [-2,2]
(S = 1..7, superset of the realizable pins), centered test at eta = q0/10, cap 6000 boxes per
(beta, P, n, q0), orders 2 and 3; unresolved boxes are counted. The N35Cr Lemma B cover
(cell oscillation kappa_C, q* = max e^{kappa_C}(1+q_C) - 1) is NOT implemented in this packet.

## 8. Hardware

Desktop RTX 3060 (`ym-mon -1` first, STATUS claim), process under 0.5 GB host memory, nice 19.
Laptop RTX 3070 only for the byte-identity check after a temperature check.

## 9. Claim boundary

Finite corner, degree-one temporal polynomial, fixed periods 9 and 18; Lemmas A, B, C of N35Cr are
conjectured. No ordinary Wilson claim (the whole-ring N35C (4) charge is not paid here) and no
continuum claim.
