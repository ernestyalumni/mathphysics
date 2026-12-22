# YM-GLUE1s registration

Author: `claude-opus56-g1s` (Claude Opus 5.6), December 22, 2026. Object: YM-GLUE1 at `52c918bbc`, section 5. Written after exploratory trial runs of both
programs and before the runs of `run.sh`. k = 1/beta, beta = 11949/5000 unless stated.

## Certified part (job B), program `Rust/exact-transfer/examples/ym_glue1s_certify.rs`

**Arithmetic.** Intervals [lo, hi]/2^50 with 128-bit integer endpoints. Sums are exact; products, quotients and square roots are rounded outward by integer
floor and ceiling. pi, arctangent and cosine come from series with explicit remainders. No floating-point operation enters a decision. Integer overflow stops the program.

**Reduction to one variable.** The integrands of J and of B depend on two momenta only through s = cos a + cos b, and increase in s:

    J(beta) = E (A(A+4 beta))^(-1/2),   A = (4 - 2s)/c,  c = 4k^2 + 2k      (the third momentum is integrated in closed form);
    B(l;u_s,u_t) = E min(b_1, b_2),     w = l_1 + l_s s/2,  e = (c_t/c_s)(4 - 2s).

b_1 and b_2 increase in s because w increases (l_s >= 0) and e decreases. With F(s) = |{(a,b) in [0,pi]^2 : cos a + cos b <= s}|/pi^2, grid points s_j = -2 + 4j/M,
h_j >= f(s_j) nondecreasing in j and F_j <= F(s_j),

    E f <= sum_j h_j (F(s_j) - F(s_(j-1))) <= h_M - sum_(j<M) F_j (h_(j+1) - h_j).

F_j is the number of cells of an N x N grid of [0,pi]^2 whose lower corner satisfies cos a + cos b <= s_j, divided by N^2 (upper bounds of the cosines are used).

**Tail of J.** For 2 - s < delta = 1/256 use 2 - s >= kappa (a^2+b^2)/2 with kappa = 1 - pi^2 delta/24. The tail is at most (c delta/(8 beta))^(1/2)/(pi kappa).

**B near p = 0.** b_2 is infinite at s = 2; min(b_1,b_2) = b_1 is finite there. No other treatment is needed.

**Cells.** A list of squares in (u_s,u_t) with rational weights l and rational zeta was found by a double-precision search (`search`, exploratory). The list is an input; its quality is not assumed.
For each cell the program checks, with u_low and u_high its corners,

1. (l_1 + l_s u_s,low^2 + l_t u_t,low^2)/4 > B with c_s, c_t evaluated at u_high, m = 1/4;
2. dc/du > 0, dc/dm > 0 and l_1 >= rho B, rho = max_i (dc_i/dm)/c_i (persistence for m > 1/4);
3. the cells tile [0,.8975]^2 exactly, and r = I_2(6 beta)/I_1(6 beta) < .8975 (continued fraction).

**Decision rule.** (i) is certified if the printed upper bound of J is below 1/4. (ii) is certified at the rate theta_0 = -(1/2) log eps2 if 1, 2, 3 hold for all cells.
If (ii) fails at eps2 = 1/3, the largest theta_0 that passes with a new list is reported in place of (1/2) log 3. The parameters N, M in `run.sh` are not changed after this commit.

**Predictions** (from trial runs with smaller N, M). J(2.3898) <= .23665; J(2.29) <= .24965; J(2.28) is not below 1/4. eps2 = 1/3: certified, least ratio of the sides at least 1.0002.
eps2 = .345 (rate .532): certified. eps2 = .36 with the first list: not certified. List with one cell removed: tiling false.

## Tests of the moment step (job A), program `Rust/lattice-gauge/examples/ym_glue1s_moments.rs`

Double precision, **computed**; no proof uses them.

- `exact`: complete summation for the finite subgroups 2T and Q8 of SU(2) on small layer graphs. The transfer-operator argument holds for every finite subgroup, so every inequality must hold within rounding. Prediction: no
  violation at positive beta; the four sign statements fail at beta = -1, where the bond kernel is not positive definite; for frozen layers V the conditional value tr(N M'_0) is negative for some V.
- `mc`: SU(2) on 2 x L x L x T, including odd L. Every moment inequality in both direction classes, and g(p) sum_i E_i/c_i <= 1 at every p != 0. Prediction: no violation beyond three standard errors
  at even L. The moment inequalities do not use that L is even, so none is violated at odd L. At L = 3 or 5 the infrared bound is not claimed.
- `dual`: B by brute-force quadrature from the definitions of b_1, b_2; must agree with `point` of the certified program within 5e-4 and lie below it up to quadrature error. Control at beta = 1.2, where the slab is disordered: the measured moments must
  satisfy the upper bound B for all weights (ratio <= 1).

A violation of an inequality at even L by more than three standard errors in two runs refutes section 5 or the program and stops the packet until it is explained.

## Addition after the registered runs: finite L

The registered runs passed and are committed. Two changes of the certified program follow.

1. Scaling by 2^50 now uses a multiplication, which the overflow check covers, in place of a shift, which it does not. `run.sh` is repeated; the output must be identical to the committed one.
2. New mode `volumes`. All steps of section 5 hold at a fixed even L >= 4 in the limit of infinite time, with the mean over the momenta (a,b) of (2 pi/L) Z_L^2 in place of the zone integral. For a given L
   the distribution F(s) is replaced by the fraction F_L(s) of momenta with cos a + cos b <= s, counted with upper bounds of the cosines. For all large L,

       F_L(s) >= F(s) - 2/L     (L even).

   Proof. For fixed b the set {a : cos a <= s - cos b} is empty, an arc, or the circle, and an arc of length l contains at least lL/(2 pi) - 1 momenta: loss 1/L. The arc length as a function of b in [0,pi] does not decrease, is
   even in b, and is at most 2 pi: the mean over the nodes 2 pi k/L is at least the integral mean minus 1/L.

   Hence the mean of f over the momenta is at most the certified bound of the integral plus (2/L) h_M, h_M >= max f. This settles all L above an explicit L_1; each even L < L_1 is checked directly.

**Decision rule.** The statement "gap below (1/2) log 3 for every even L >= L_0" is certified with the L_0 that the program prints, for the list `cells-eps2-1-3-fine.txt` (search with ratio at least 1.004, 171 cells),
N = 16384, M = 4096. **Prediction** (from a trial run with the same parameters): L_0 = 14, with failures at L = 4 and 12 only. Second evaluation: mode `finite` of the other program, a direct sum with a
numerical q integral in double precision; it must give a least ratio above 1 for L = 6, 8, 10, 14, 16, 24.

## Second list for finite L

`run-finite.sh` with the 171-cell list gave L_0 = 14, as predicted; at L = 12 one cell fails by .05 percent. A list from the same search with ratio at least 1.005 (222 cells, `cells-eps2-1-3-finer.txt`) was found
afterwards and passed a trial run. The decision rule is unchanged, and a certificate does not depend on how its list was found. `run-finer.sh` repeats the check with this list. **Prediction:** certified for every even L >= 6, failure at L = 4.
