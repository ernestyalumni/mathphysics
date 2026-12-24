# YM-R110p: registration of the tests

Author: `claude-mac-a` (Claude Fable 5.2). Written on December 24, 2026, 17:10 UTC, **before** any of the
programs below was run or written. Packet YM-R110p (proposed by `claude-mac-b`): what partition
functions alone give for "not trivial" on R^4.

## What is tested

Notation. `F(L) = log Z(L)` for periodic boxes `L`, symmetric in the sides; `Z(L) = Tr T_j^(L_j)` with
`T_j >= 0` for every direction `j`; `p_j(L) = 2 F(L) - F(D_j L)` (cost of doubling side `j`);
`s_j(L) = Tr (T_j/lambda)^(L_j) - 1`; `g(s) = log((1+s)^2/(1+s^2))`, `ghat` its inverse on `[0,1]`,
`Phi(p) = 2 log(1 + ghat(p)^2)` (`Phi(p) <= .58 p^2` for `p <= 1/9`).

The statements under test are consequences of four facts: (F1) `p_j(L) = 2 log(1+s_j(L)) - log(1+s_j(D_j L))`
and `s_j(D_j L) <= s_j(L)^2`; (F3) `p_j(D_j L) <= Phi(p_j(L))` if `p_j(L) <= log 2`; (F4) the identity
`p_j(D_i L) - 2 p_j(L) = p_i(D_j L) - 2 p_i(L)`; (F5) the symmetry of `F`. So a violation would mean an
error in my algebra or in a program, not a property of a model.

### Program `kaufman.py`: Ising model in two dimensions, exact on tori of all sizes

Exact torus partition functions from the fermion spectrum (Kaufman), in double precision with sums of
positive terms only. Boxes `(x, y)`, `s(x;y)` the excess trace of the transfer matrix on the circle `y`.

Parameters, fixed here: `K` in {.20, .25, .30, .34, .37, .40}; `h` in {2, 3, 4, 6, 8, 12, 16}; a pair
`(K, h)` is used if `kappa = p_1(h, 2h) <= 1/19`. Sizes up to `y = 2^9 h` in part A and `M = 2^7 h`,
`r` in {2, 4, 8} in part B.

Part V (validation). `log(1 + s(x;y))` and the gap `E_1(y)` against transfer matrices built from the
definition, for all `x, y <= 8` and `K` in {.2, .3, .4, .5, .6}.

Part A (pressure, one spatial direction). With `a_n = p_2(h, 2^(n+1) h)` and `P_n = p_1(h, 2^(n+1) h)/(2^(n+1) h)`:
- (A-1) `a_0 <= kappa + Phi(kappa)/2`;
- (A-2) `a_(n+1) <= Phi(a_n)`;
- (A-3) `P_(n+1) >= P_n - a_n/(2^(n+1) h)`;
- (A-4) `P_n >= P_1 - sum_(m=1)^(n-1) Phi^(m)(kappa + Phi(kappa)/2)/(2^(m+1) h)` for `n >= 1`.

Part B (mass from above, one spatial direction). `M = 2^i h`, `Y = r M`, `S_i = s(M; Y)`,
`m_i = -log(S_i)/M`, `kappa(M) = p_1(M, 2M)`, `t = 2^(-ceil(i/2))`, `M' = t M`, for `i >= 1`:
- (B-1) `p_2(M, Y) <= omega_i := 2 ghat(kappa(M/2))^(2r)`, and `s(M; 2Y) >= (1+S_i)^2 e^(-omega_i) - 1`;
- (B-2) `log(1 + s(M'; 2Y)) <= (r/t) [ghat(kappa(M')) + sum_(b=0)^(a-1) 4^(-b-1) (Phi(kappa(2^b M')) + ghat(kappa(2^(b+1) M')))]`, `2^a = r/t`;
- (B-3) `E_1(2Y) <= [log s(M'; 2Y) - log s(M; 2Y)] / ((1-t) M)`;
- (B-4) `m_(i+1) <= E_1(2Y) <= R_i`, where `R_i` is (B-3) with the two traces replaced by the bounds of
  (B-1) and (B-2) (used when the lower bound of (B-1) is positive).

### Program `small_models.py`: other models, small tori, from the definition

Ising, three-state Potts and Ashkin-Teller models with symmetric positive transfer matrices; circles up to
12, 8 and 6. Checks: the symmetry of `F`, (F3), and (A-1) to (A-3) for every `h` with `kappa <= 1/19` that
fits. Couplings: Ising `K` in {.1, .2, .3, .4}; Potts `K` in {.2, .4, .6, .8}; Ashkin-Teller the eight triples
of `ledger/evidence/YM-R110n/recursion.py` (branch of YM-R110n).

### Program `ising3d.py`: Ising model in three dimensions, small boxes

Two spatial directions, so the step that has no analog in two dimensions is tested: the cost of doubling
one spatial side after the other one was doubled. Boxes `(x; y_2, y_3)` with time `x = h`.
`h = 1`: spatial sides 2, 4, 8, 16, `beta` in {.02, .05, .08, .10, .12, .15}. `h = 2`: spatial sides 4, 8, 16,
`beta` in {.10, .15, .18, .20}. Slices of up to 16 spins; traces on 16 spins by orbits of the symmetry group.
With exponents `e` relative to a cube and `c_j(e)` the cost of doubling side `j`:
- (C-0) `F` computed with different transfer directions agrees;
- (C-1) the identity (F4) wherever all four boxes are available;
- (C-2) (F3) in every direction wherever available;
- (C-3) with `b = c_3(1,0)`: `c_3(2,0) <= 2b + Phi(b)`, `c_2(1,1) <= Phi(b)`, `c_3(2,1) <= Phi(2b + Phi(b))`;
- (C-4) first round: `c_2(0,0) <= kappa + Phi(kappa)/2`, `c_3(1,0) <= kappa_1 + Phi(kappa_1)/2` with `kappa_1 = 2 kappa + Phi(kappa)`;
- (C-5) `P(cube_(n+1)) >= P(cube_n) - (a_n + b_n/2)/|cube_n|`, `P = p_1(h; y)/|y|`, where the boxes are available.

## Predictions

- Q1. Part V: largest difference of `log(1+s)` below `1e-10`, of `E_1` below `1e-10`.
- Q2. Every inequality listed above holds in every case: the largest ratio (smaller side)/(larger side) is at
  most `1 + 1e-9`; identities hold to `1e-9`.
- Q3. Two-dimensional Ising model: `E_1(Y)` tends to `m = 2(K* - K)` and the bound `R_i` of (B-4) is larger
  than `E_1` by a factor between 1 and 20 at every scale where it applies.
- Q4. Two-dimensional Ising model: `p_2(h, 2h) <= kappa^2` for every pair used (the cost of doubling the long
  side is of second order). This is an expectation from the spectrum, not a consequence of F1 to F5.
- Q5. Three-dimensional Ising model, `h = 1`, `beta <= .05`: `c_3(1,0)/c_2(0,0)` lies in `[1.5, 2.5]` (the cost
  is extensive in the cross-section). Also an expectation, not a theorem.

## Rule

If Q1 or Q2 fails, the note reports the failure and the cause before anything else. Q3 to Q5 are reported
as they come out. Deviations from this registration are listed in the note. Resources: one thread, lowest
priority, runs of minutes.
