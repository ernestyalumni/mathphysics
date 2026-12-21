# YM-R552starr. Cross-family review of YM-R552star

Reviewer: Grok 4.7, run headless on the note, its cited sources and the certificate data, without the author's programs. Text below is the reviewer's, unedited. Programs and logs: `ledger/evidence/YM-R552starr/grok/`. A separate same-family recomputation of the side-6 certificate is in `ledger/evidence/YM-R552starr/output.txt`.


Reviewer: Grok 4.7, a different model family from the author. Independent check of `YM-R552star-covered-gates.md` in this directory, using the cited notes and `certificate-data.txt`. No web and no installs. New arithmetic is in the Rust programs `verify_star.rs`, `verify_poly.rs`, `verify_comb.rs`, and `verify_bounds.rs` (standard library only, one thread). Exact means rational or modular integer arithmetic. Interval means an outward rational enclosure. Floating point is labeled where it is used, and it is not treated as a proof.

## Verdicts

| Claim | Verdict |
|---|---|
| Theorem 4.1 and identity (4.1) | ACCEPT |
| Theorem 3.1, including the {0,1}^4 statement | ACCEPT |
| Theorem 2.1 | ACCEPT WITH CHANGES |
| Section 6 | ACCEPT WITH CHANGES |
| Section 7 | ACCEPT WITH CHANGES |

No theorem was refuted. The changes are missing justifications and two places where a printed sentence says more than the proved statement. Details are below.

## Theorem 4.1 and (4.1) — ACCEPT

### The weighted-sum inequality, derived from the gate

The gate on a translate `b` of the patch, with positive weights `w_z` and `W = sum w_z`, is not itself weighted. The weight enters only in the certificate. Write `A_b = sum_z w_z Q_{b+z}` and write `u_b°` for `u` minus its conditional expectation given the exterior of the patch.

Each `Q_i` is the projection off the sigma-field of the complement of `V_i`. The exterior of the patch is contained in that complement, so the tower property gives `E[Q_i u | exterior] = 0`. Hence `E[A_b u | exterior] = 0` and `<A_b u, u> = <A_b u, u_b°>`. Completing the square,

`||A_b u||^2 >= 2a <A_b u, u> - a^2 ||u_b°||^2`

for every real `a`. On an interior test every active index lies in exactly `|C|` full patches, so

`sum_b <A_b u, u> = W D_u`, `sum_b sum_z ||Q_{b+z} u||^2 = |C| D_u`.

The gate `g ||u_b°||^2 <= sum_z ||Q_{b+z} u||^2 + eps_b osc(u)^2` therefore yields

`g sum_b ||u_b°||^2 <= |C| D_u + sum_b eps_b osc(u)^2`.

The choice `a = g W / |C|` produces

`sum_b ||A_b u||^2 >= (W^2 / |C|) (g D_u - (g/|C|) sum_b eps_b osc(u)^2)`.

Expanding the left side gives `sum_delta C_delta G_delta` with the raw autocorrelation `C_delta = sum_z w_z w_{z+delta}`, not the `S_2`-normalized overlap of YM-R552bg. Multiplying by the certificate coefficient `M > 0` and setting `kappa = M W^2 / |C|` is the step the note quotes from R552bg (3). For the rectangle `6 x 6 x 5 x 5` the same identity is averaged over the six orientations. The stabilizer of the side lengths inside `S_4` has order 4, so the average of `C` over all 24 coordinate permutations is exactly the uniform average over those six orientations. Using the minimum gate on every orientation preserves the inequality.

### Identity (4.1)

For an even finitely supported Gram matrix,

`sum_delta G_delta = sum_delta (M C_delta + b_delta) G_delta + sum_delta (1 - M C_delta - b_delta) G_delta`,

and `int G-hat d sigma = sum_delta b_delta G_delta`, because `b_delta` is the cosine moment of `sigma`. The zero offset contributes `-(M C_0 + b_0 - 1) G_0`. The four near orbits are exactly the offsets of max-norm 1, and their coefficients vanish by the linear system. Every remaining offset is far. So the displayed line (4.1) is an equality if "far" runs over all non-near offsets, including those outside the support of `C`.

On that support the solver checks `1 - M C_delta - b_delta > 0`. Off the support, `C_delta = 0` and `|b_delta| <= b_0`, because each Chebyshev factor `T_n(c)` satisfies `|T_n(c)| <= 1` for `|c| <= 1` and `b_0` is the total mass. The solver also checks `b_0 <= 1`, so those coefficients are nonnegative. Fact (F1) is an identity: `G-hat(k) = ||sum_i e^{i k·i} Q_i u||^2 >= 0`, the sine terms cancel because `G` is even. Fact (F2) makes `G_delta >= 0` for max-norm at least 2, so the far remainder is nonnegative. Dropping it and the integral produces

`||A u||^2 >= (kappa g - loss) D_u - (kappa g / |C|) sum_b eps_b osc(u)^2`

with `loss = M C_0 + b_0 - 1`. That is the statement of Theorem 4.1.

The site gap in (F2) is `n - h + 1`. For `h = floor(n/2)` this is at least `n/2 + 1`. It is strictly larger than half a block side, which is the diameter hypothesis stated in YM-R552ir (1.1). I did not re-prove that the interaction diameter is eventually that small.

### Certificate replay

`verify_star` reads the weights and atoms, builds the raw autocorrelation, builds the Chebyshev moments, and solves the 4-by-4 system for `M` and the three masses. It does not start from the published `M`. Positivity, the four near equations, `b_0 <= 1`, every far offset in the autocorrelation range, `kappa`, `loss`, and the published threshold were checked in exact arithmetic.

| Patch | W | C_0 | far offsets | min far coefficient | threshold |
|---|---|---|---|---|---|
| [6]^4 | 579696 | 302670512 | 121, none ≤ 0 | 0.002985539915 at (2,0,0,0) | 37388479795/43172762984 |
| [7]^4 | 999832 | 493737744 | 205, none ≤ 0 | 0.004866883361 at (2,0,0,0) | 39917366858579/55481353566432 |
| [8]^4 | 1709392 | 869470992 | 325, none ≤ 0 | 0.005394413603 at (2,0,0,0) | 255567258048/422323349053 |
| 6×6×5×5 | 412768 | 214172392 | 121, none ≤ 0 | 0.003767100034 at (2,0,0,0) | 812174009425/841238520256 |
| [16]^4 | 22872304 | 11021044432 | 3871, none ≤ 0 | 0.005093704834 at (2,0,0,0) | 434927078912/2043524571361 |

Sides 6, 7, 8 and the box were replayed in this sitting (`star6.log`, `star7.log`, `star8.log`, `starbox.log`, all exit 0). Side 6 also matches the published `M`, the three masses, `kappa` and `loss` over the common denominator `N = 991967816189`. Side 16 was replayed as well (`side16.log`, exit 0): 3871 far offsets, none nonpositive, and the same published threshold. Every printed `kappa`, `loss`, `g_0` and rate-at-`g=1` in the theorem table matches the corresponding log to the printed digits. The near equations are exact, not approximate. The minimum far coefficient is strictly positive in every case, and it sits at offset `(2,0,0,0)` in every case, as the note says.

### What this acceptance does not cover

I did not re-check the numerical room between the test support `D[J/4]`, the read region `D[J/3]`, and the omitted indices at distance `J/5` in YM-R552bi Section 2. The identity for a full interior patch does not depend on that room. The transfer from the patch inequality to every interior test does.

Section 5 of the note (the `t*` curve, the claim that the best side-6 threshold is 0.8634, and the block-count thresholds from 750 to 900 blocks) was not recomputed.

## Theorem 3.1 — ACCEPT

### (a) and (b), by hand and by exact arithmetic

The symbol identity

`4 (1 + e_1/2 - e_3/2 - e_4) = sum_mu (1 - c_mu) prod_{nu ≠ mu} (1 + c_nu)`

was expanded in the elementary symmetric polynomials. The cleared difference has no terms (`verify_poly`). For `c_mu in [-1,1]` every factor `1 ± c_mu` is nonnegative, so `G-hat^ax >= 0`. Substituting all `c_mu = 1` gives `G-hat^ax(0) = 0`. In the coordinates `c = (1-u)/(1+u)` the same symbol is `4 (sum u) / prod(1+u)`.

The odd Dirichlet modes have `a_j^2 = 2/((r+1) u)` with `u = tan^2(pi j / (2(r+1)))`, and the even modes have `a_j = 0`, because `sum_{z=1}^r sin(z theta) = cot(theta/2)` for `theta = pi j/(r+1)` and `j` odd. Thus `P(j) = 2/(r(r+1) u)`. The program checks `sum P = 1` through `r = 6` to 12 decimals, and the exact count `E[u] = 1/r` for `r` odd and `1/(r+1)` for `r` even, for every `r = 1,...,39`. By hand, `E[u/(1+u)] = 1/(2r)`. Hence `x = u - 2u/(1+u)` has `E[x] <= 0`.

- Side `r_4 = 1`. The cleared cyclic sum of squares is the zero polynomial. The resulting bound `E[Q] <= 1` is sharp when every side is 1.
- Side `r_4 = 2`. The cleared numerator of `16 P (1+3 e_1) (RHS - (Q-1))` has 47 terms and a negative coefficient. `(1+e_1)^13` times that numerator has every coefficient nonnegative (minimum 6). This is the author's power 13, confirmed exactly. A grid of 16568 nonnegative rational samples is nonnegative as well, which is only a check; the coefficient certificate is the proof. It holds for all `u,v,w >= 0`.
- Sides `r_3 = r_4 = 3`. The averaged factor is the displayed rational function of `X = D+6`. Clearing `a(D) <= 1/(1+2D)` produces `N(X) = X^3 + 12 X^2 - 48 X - 352`, and the note's cubic is `16 N`. At `X = 6`, `N = 8` and the note's cubic is 128. `N'(X) = 3(X^2 + 8X - 16)` has positive root `-4 + sqrt(32) < 2`, so `N` is increasing and positive on `[6, infinity)`. The two-variable remainder, after clearing, has its minimum on `0 <= p <= e^2/4` at an endpoint, and both endpoints dominate `(e/8)(e^2 - 2e + 4) > 0` for `e > 0`. So (b) holds for every such box.

### (c) and the sample of boxes

`gamma_I = 1/E[Q]`, with `Q = prod(1+u_mu)/(4 sum u_mu)` and the mode law above. `verify_bounds` encloses `pi` by the Machin series, then sine and cosine by an alternating Taylor enclosure at scale `10^18` with an explicit next-term remainder. Self-test: the enclosures of `sin(pi/6)`, `cos(pi/3)` and `sin(pi/2)` contain `1/2`, `1/2` and `1`. Cubes of side 2, 3 and 4 contain the exact values `27/16`, `567/376` and `625/501`.

| Box | Interval for gamma | Comparison with 1 |
|---|---|---|
| [5]^4 | both ends truncate to 1.0176341028 | lower > 1 |
| 6×5×5×5 | both ends truncate to 0.9759356066 | upper < 1 |
| 6×6×5×4 | both ends truncate to 1.0057307672 | lower > 1 |
| [6]^4 | both ends truncate to 0.8357111993 | upper < 1 |

These match the note's 1.017634, 0.97594 and 1.00573, and the axis value 0.835711 from YM-R552opt. The comparison with 1 is exact on the rational interval; the decimals are truncations of both ends, so each gamma lies in an interval of length `10^{-10}` about the printed value.

The census of shapes with `r_1 >= r_2 >= r_3 >= r_4`, outside (a) and (b), and with at most 750 blocks, has 59 shapes. The note's count is 59. Of these, 58 have gamma interval entirely above 1, none straddle 1, and the only one entirely below 1 is `6×5×5×5`. Theorem 3.1(c) stops at 749 blocks and therefore excludes that one shape. Every box with at most 749 blocks outside (a) and (b) has gamma > 1 by this enclosure. There are also 70 shapes with all sides at most 5, matching the note. Those outside (a) and (b) are among the 59 and are above 1. Those inside (a) or (b) are covered by the polynomial proofs. The single-block interval dips below 1 by less than `10^{-8}` because of outward rounding; the exact value is 1, from the one-point matrix and from (a).

I did not rank the 58 shapes above 1. The sentence "the least of the others is 1.00573, at 6×6×5×4" is consistent with the value I computed for that shape, and I did not prove that no other shape lies between 1 and that value. The theorem does not need the ranking.

### The {0,1}^4 statement

`verify_comb` evaluates `gamma` for every nonempty subset by modular elimination over four primes, with a second prime set in reserve, and reconstructs the fraction by the Chinese remainder theorem using modular multiplications. All 65535 matrices are nonsingular. The minimum is exactly `7/8`, attained by 24 subsets. One minimizer is the four-point set `(0,0,1,0), (1,1,1,0), (1,0,0,1), (0,1,0,1)`. No subset lies below `7/8`.

Subcube values, by dimension 0 through 4: `1`, `5/4`, `3/2`, `27/16`, `27/16`. Two-point sets `{0, e}` with `s` nonzero coordinates: `5/4`, `1`, `15/16`, `15/16` for `s = 1, 2, 3, 4`.

The sentence "The 2^s families of a diagonal offset have gamma = 5/4, 3/2, 27/16, 27/16" matches these full subcubes, which have `2^s` points. It does not match the two-point diagonals for `s >= 2`. Read as a statement about the subcubes, it is true, and those values are all at least `5/4 > 1`, so they certify nothing against a gate of at most 1. The two-point values `15/16` are still above `1/2` and above `7/8` is not true of them, but the global minimum on the whole power set is `7/8`, which is what the theorem uses.

### The appeal to nondegenerate cores

YM-R552ir Lemma 3.1 was checked, including the geometry: the core `K_i = n i + [h, n)^4` meets `V_j` only for `j = i`, because a coordinate shift of `+1` starts at or after the right end of the core and a shift of `-1` ends at the left end of the core. A test measurable on that core is killed by every `Q_j` with `j ≠ i`, so the gate forces `(g-1)` times a core variance to be at most the defect. Under the note's nondegeneracy hypothesis and vanishing defects, `g <= 1`. Nondegeneracy of the native law is an assumption in that lemma, and it remains an assumption here. The gamma bounds themselves do not use it. The sentence "no argument of the class certifies (Q*)" uses it, and it is stated as a hypothesis.

## Theorem 2.1 — ACCEPT WITH CHANGES

### (a) — the classification, accepted

The written proof was checked step by step.

- Step 1. On a two-dimensional face, a diagonal pair and a three-point set each leave a missing corner. The face positions that this corner covers, with the other two indices bounding, meet only those blocks. The crossing is uncovered. The search below agrees on the diagonal and on the L.
- Step 2. Covered crossings let nearest-neighbor steps in different coordinates be swapped, so a nearest-neighbor component is square-convex. A shortest path is monotone, and the box it spans lies in the component. A square-convex nearest-neighbor-connected set is a rectangle.
- Step 3. Two components at max-norm distance 1, with smallest `l_1` distance `t in {2,3,4}`, span a `t`-dimensional cube whose intersection with the family is exactly the two endpoints. Those two blocks form an uncovered crossing.

A separate program enumerates crossings directly. Blocks are scaled by 2 with overlap parameter `1/2`. A crossing of a `mu`-face of one block and a `nu`-face of another is covered only if the family contains the block that takes the covering index in both coordinates. Sanity checks that passed: one block; two face-adjacent blocks; the diagonal `{(0,0,0,0),(1,1,0,0)}`; the L; the `2×2` square.

| Family | Tested | Counterexamples |
|---|---|---|
| All 65535 nonempty subsets of {0,1}^4 | 81 boxes (the expected count), 65454 non-boxes | 0 covered non-boxes, 0 boxes with an uncovered crossing |
| All sets of size at most 3 in {0,1,2}^4 | 88641 | 0 |
| All interval boxes in {0,1,2}^4 | 1296 | 0 |
| Every such box plus or minus one grid point | 104895 | 0 |
| Random connected sets of size about 4 through 10 | 4000 | 0 |

This is not an enumeration of all of `Z^4`. Together with the proof, it is the check I can make. I found no counterexample.

### (c) — the trial bound is proved; the limit is not

For the uncovered crossing, with unit-variance face tests `f_A`, `f_B` of correlation `rho > 0` and `u = f_A + f_B`,

`||Q_A u||^2 = ||Q_A f_B||^2 <= 1 - rho^2`,

and the same for `B`. Then `Var(u) = 2(1+rho)` and

`sum_{i in I} ||Q_i u||^2 / Var(u) <= (1-rho^2)/(1+rho) = 1 - rho`.

So `g_I <= 1 - rho` on these linear tests. Clipping to bounded tests is asserted and was not re-proved.

The sector calculation was checked. The continuum angle is `3 pi/2`. The faces sit at `theta = pi/2` and `theta = pi`. The zero-frequency Dirichlet Green function on a strip of width `T` is `s(T-t)/T`. Then `G(pi/2, pi/2) = G(pi, pi) = pi/3` and the cross term is `pi/6`, so the correlation is `(pi/2)(pi/2) / ((pi/2) pi) = 1/2`. The order of limits in the note is a coherent limsup skeleton if each limit exists.

What is not proved, and what the note itself marks as uncited: convergence of the lattice Dirichlet Green function to the continuum Green function, the dilation to the sector, the disappearance of the mass, and the transverse spreading. The vector-field reduction to a tangential scalar near the edge is a sketch. Until those limits are given a reference or a proof, (c) is a theorem with a gap. I found no counterexample to the conclusion `limsup g_I <= 1/2`. The change I would ask for is a citation or a proof of the Green-function limits. The trial inequality and the sector arithmetic can stand as written.

### (b1) — accepted

On a transverse mode, `2 cosh kappa = 2 + mu^2 + lambda_trans`. With `lambda_trans = 0` this is `cosh kappa = 1 + mu^2/2`, so `sinh(kappa/2) = mu/2` and `kappa = 2 arcsinh(mu/2)`. A positive transverse eigenvalue only increases `kappa`.

The layer correlation is

`rho^2 = sinh(kappa s) sinh(kappa(T+1-t)) / (sinh(kappa t) sinh(kappa(T+1-s)))`.

For `delta = kappa(t-s) > 0` and positive arguments, `sinh(x+delta)/sinh(x) = cosh delta + coth(x) sinh delta >= e^delta`, because `coth(x) >= 1`. Both factors contribute, so `rho <= exp(-kappa(t-s))` with `t-s = h+1`. If a layer sits at 0 the sinh factor vanishes and `rho = 0`.

The algebra of YM-R552bi (3) was checked. With `A = E[f|X]`, `B = E[f|Y]`, `s = Var A + Var B` and `W = Var f`,

`s^2 = Cov(f, A+B)^2 <= W ((1+rho) s + 2 eta)`.

Either `s <= (1+rho) W`, or dividing by `s` gives the same closed bound `s <= (1+rho) W + 2 eta`. Then `E Var(f|X) + E Var(f|Y) = 2W - s >= (1-rho) W - 2 eta`. The path induction `g_I = (1-rho_I) min(g_{I_1}, g_{I_2})`, with `g = 1` at a leaf, produces YM-R552bi (4). The identification of the child kernel with the conditional law at the induced pins was read as a Markov claim and was not rebuilt from the collar geometry.

### (b2) — the site bound, including the odd junction

The one-dimensional partition `chi = (1 ± c_j)/2` gives `S_x = (1+c_j^2)/2` and `S_x - S_xy = c_j (c_j - c_y)/2`. On the hyperbolic profile `c_j = 1 - eps (cosh(j theta) - 1)`, with `cosh theta = 1 + mu^2` and `eps = 1/(cosh((h+1) theta/2) - 1)`, an interior site whose both neighbors lie on that profile satisfies

`S_x + mu^{-2} sum_y (S_x - S_xy) = 1 + eps - (1/2)(1-c)(1 + 2 eps - c) <= 1 + eps`.

The edge `j = 0`, which has only the inside neighbor, gives `1 + eps/2`. At an even separation the midpoint has `c = 0`, so every difference term vanishes and the site value is `1/2`.

For odd separation `N = h+1 = 2t+1` the two central sites are neighbors and are negatives of each other. Let `c*` be the value the hyperbolic profile would have taken one step past the junction. Convexity of `cosh` gives

`(cosh(t theta) + cosh((t+1) theta))/2 >= cosh((t+1/2) theta)`,

which rearranges to `c + c* <= 0`. The true site value equals the two-neighbor profile value plus `(c/(2 mu^2))(c + c*)`. The correction is nonpositive while `c > 0`, and the profile value is at most `1+eps`. The symmetric central site has the same quadratic value. So every site obeys the one-dimensional bound `1+eps`.

In four dimensions, if each coordinate contributes a factor `s_nu <= 1`,

`prod s + sum_nu (1+eps - s_nu) prod_{≠ nu} s = P(at most one failure) + eps sum_nu prod_{≠ nu} <= 1 + 4 eps`,

because the probability is at most 1 and each product is at most 1. Therefore `g_I >= 1/(1+4 eps)` for every box and every `n`, once the additive Schwarz reduction is granted.

That reduction is the one-line Cauchy–Schwarz argument in YM-R552ir Section 4.2: if `w = sum R_i^T w_i` and `sum w_i^T Q_ii w_i <= C_0^2 w^T Q w`, then `lambda_min(BQ) >= C_0^{-2}`. I checked the one-line step. I did not re-derive the discrete Sobolev bound elsewhere in that section; (b2) does not use it.

The bound degenerates at `mu = 0`, where `eps` is infinite. A floating-point scan over `h = 1,...,64` and `mu` from `10^{-4}` to `100` (ratio 1.15) found no site slack below `-10^{-9}`. The most negative raw slack was about `-4×10^{-16}`, at a tiny `eps`, which is rounding noise. The scan is not the proof; the algebra above is.

### (b3) — not closed

The Gaussian integral over the cross-section links `b_t` was followed, and it leaves a chain `sum <a_t, K a_t> + <Delta a_t, R Delta a_t>` with the stated `K` and `R`. Increasing an end weight from `R` to the identity increases the diagonal blocks of the two-slice precision and decreases `||P^{-1/2} C Q^{-1/2}||`. The sentence that the relevant slices are `h` apart rather than `h+1`, because the last `t`-links of `Y` depend on the next slice, was read and not rebuilt from the indexing.

The spectral claim `K >= lambda R` on relative 1-forms, with no relative harmonic forms, and with `lambda` the minimum of the coexact eigenvalue and (when `mu > 0`) the lowest Dirichlet eigenvalue, was not re-proved. The formula for the lowest coexact eigenvalue as the sum of the two smallest one-dimensional Dirichlet eigenvalues `2 - 2 cos(pi/(L_i+1))` was not re-derived. E5 and F5, the ten small boxes, are not in this directory. The scalar half of (b) stands without (b3). The Maxwell and Proca halves of (b) should be marked as depending on this spectral input until it is proved or the external checks are reviewed.

## Section 6 — ACCEPT WITH CHANGES

### Massive scalar, accepted

A balanced bisection of `[6]^4` has three splits in each coordinate (`6 → 3 → 2 → 1`) and therefore 12 splits on every path of the product tree. By (b1), `rho <= exp(-kappa(h+1))` with `kappa = 2 arcsinh(mu/2)` and `mu = 9/n`, `h = floor(n/2)`.

The inequality `arcsinh x >= x - x^3/6` for `x > 0` follows by differentiating twice: the second derivative of `arcsinh x - x + x^3/6` is `x (1 - (1+x^2)^{-3/2}) >= 0`, and the function and its first derivative vanish at 0. Hence `kappa >= mu - mu^3/48`. The product with `h+1` is at least `9/2` for every `n >= 2`:

- even `n`: the inequality reduces to `32 n^2 - 27 n - 54 >= 0`, true for all `n >= 2`;
- odd `n`: it reduces to `16 n^2 - 27 n - 27 >= 0`, true for all odd `n >= 3`.

The program confirms the rational bound on `n = 5,...,200` and, separately, the direct `arcsinh` enclosure at `n = 2, 3, 4`: the exponents are 6.20063182, 4.77905286 and 5.80235778, matching the note's 6.2, 4.8 and 5.8. An outward exponential series gives

`(1 - e^{-9/2})^12 >= 0.874542884173`.

This is at least `0.8745` and strictly greater than the side-6 threshold `37388479795/43172762984`. The printed chain `>= 0.8745 > 0.86603` survives, and the pass against the exact threshold survives with it. The same lower bound holds for every `n >= 2`, because every such exponent is at least `4.5`.

### Proca, accepted on the stated range

The same product with `h` in place of `h+1` was evaluated by an outward enclosure of `kappa h` for every `n` from 2 through 200.

- At `m l = 10`, every `n` from 2 through 200 that the note claims (`n = 6, 8, 10` and every `n >= 12`) has its own rigorous lower bound above the side-6 threshold. For `n >= 201`, `h >= (n-1)/2` and `kappa >= mu - mu^3/48`, so `kappa h >= L(n) = (ml/2)(1-1/n)(1 - ml^2/(48 n^2))`. Both factors in `n` increase, so `L` is minimized at `n = 201`, where `L = 4.97486782` and `(1-e^{-L})^12 >= 0.9201662183`, still above the threshold.
- At `m l = 9`, every claimed `n` through 200 (even `n >= 16`, and all `n >= 68`) likewise passes. The same tail at `n = 201` has `L = 4.47742491` and `(1-e^{-L})^12 >= 0.8718549605`, above the side-6 threshold, and larger `n` only increase `L`.

No claimed `n` failed. The two "for every n" sentences survive.

### Massless scalar, accepted

The upper bound was re-derived, not only evaluated. On the union of `r` blocks the coverage multiplicity `c(x)` is 1 off the overlaps and 2 on them, and `h < n` so no site lies in three blocks of one coordinate. There are `(r-1) h` overlap sites in one coordinate. With `N = r n + h + 1`,

`sum_{j=1}^{N-1} sin^2(pi j / N) = N/2`,

so the overlap excess is at most `(r-1) h` against a mass `N/2`, and the one-dimensional coverage ratio is at most `1 + 2(r-1)h/N`. The ground state is a product, so the four-dimensional ratio is at most the fourth power. For `v = Q phi_1`, the Rayleigh quotient of the block form contributes `lambda_big / lambda_block` times that coverage. The eigenvalues are `16 sin^2` of the one-dimensional angles, and the 16 cancels, leaving

`g_r <= [sin(pi/(2N)) / sin(pi/(2(n+h+1)))]^2 (1 + 2(r-1)h/N)^4`.

Evaluated for `n = 2,...,40`, the rigorous upper envelope is largest at `n = 2` and equals 0.73928859, 0.61528585, 0.51811073 and 0.18285119 at `r = 6, 7, 8, 16`. The note's 0.740, 0.616, 0.519 and 0.183 are these numbers rounded upward, which is a valid direction for an upper bound. Each is strictly below the corresponding certificate threshold.

### U(1), the arithmetic only

The displayed continuum expression equals `(3/13)^2 (18/13) (23/13)^3 = 1971054/4826809 ≈ 0.40835549`, which the note rounds to 0.41. It lies well below 0.866. Replacing sines by their arguments on a cube of continuum side 6.5 and a block of side 1.5 is a sketch. I did not turn it into a lattice theorem. The finite-beta appeal to the masslessness theorem is marked source-claims in the note, and I did not review it.

### What Section 6 claims beyond these checks

- D1 and D2 (`g_4` values 0.907, 0.951, 0.935, 0.927) are not in this directory.
- "(b2) implies that for every `m > 0` and `w > 0` some finite cube passes, because the thresholds tend to zero (R552bg (5))" was not proved. The five computed thresholds decrease, and (b2) is uniform in the box, but I did not prove `g_0(r) → 0` for the certificate family. At `m l = 9` and `w = 1/2`, (b2) itself is not what passes side 6: `1/(1+4 eps)` stays near `1/2`, below 0.866. The note correctly uses (b1) for that pass.
- Nothing here is a Wilson, induced, or native-law statement. The Gaussian conclusions should not be relabeled.

At `g = 0.95` on side 6, `lambda = kappa g - loss = 67333407882/708548440135 ≈ 0.095030`, which is above 0.095. The note's "lambda = 0.095" is the three-digit truncation.

## Section 7 — ACCEPT WITH CHANGES

Side 8 has exactly 12 splits (`8 → 4 → 2 → 1` in four coordinates). Side 16 has exactly 16 (`16 → 8 → 4 → 2 → 1`). YM-R552bi (4) gives `g >= prod (1 - rho_j)` once (b1) is available. The exact comparisons, by integer powers:

| Quantity | Value | Against the exact threshold |
|---|---|---|
| (9591/10000)^12 | 0.6058522036 | above `T_8 = 255567258048/422323349053` |
| (9590/10000)^12 | 0.6050946123 | below `T_8` |
| (908/1000)^16 | 0.2134880529 | above `T_16 = 434927078912/2043524571361` |
| (907/1000)^16 | 0.2097570627 | below `T_16` |

So a common angle `rho <= 0.0409` gives `1-rho >= 0.9591` and a product strictly above `T_8`. The next thousandth, `rho = 0.041`, does not. A common angle `rho <= 0.092` likewise clears `T_16`, and `0.093` does not. The note's "below 0.0409" and "below 0.092" are correct, and the boundary values themselves also work. This is a sharp printed digit, not a false inequality.

`-ln(0.0409) = ln(10000/409)` lies in `[3.19643279, 3.19664877]`, so it is at most 3.2. `-ln(0.092) = ln(1000/92)` lies in `[2.38596667, 2.38596670]`, so the note's 2.4 is a valid round-up. These are thresholds for `e^{-x}`, not for `kappa`. Since `kappa = 2 arcsinh(mu/2) < mu`, a bound `rho <= e^{-m w l}` does not follow from `rho <= e^{-kappa h}` by writing `m w l = mu h`. The words "about" and "asks for" in the note are carrying that gap. I would state (7.1) as the exact product, and treat `m w l >= 3.2` as an asymptotic sufficient condition for large `n`, where `kappa/mu → 1`.

The large-dyadic remark, that the admissible common angle tends to `1 - 2^{-1/2} ≈ 0.2929`, is the comparison in YM-R552bi Section 3 of `(1-rho)^{4 log_2 r}` with an `O(1/r^2)` threshold. It is not a theorem that the side-`r` certificate of Theorem 4.1 stays below that product for every large `r`. Those certificates were computed only through side 16.

The feeding paragraph, from (Q*) into R552bh and the constant `m_* = lambda / (2 max(1, 81e, lambda))`, was read and not re-proved. The defect discussion (a fixed patch defect is a charge per cell, while a localized defect costs only a finite time) matches the bookkeeping of one defect per translate and was not checked against YM-CMV7root.

## Where the note claims more than it proves

- Theorem 2.1(c) states the continuum limsup as a theorem. The trial bound and the sector arithmetic are proved. The lattice-to-continuum Green limits are uncited. The note's own "Not done" section says this.
- Theorem 2.1(b) for the Maxwell and Proca fields rests on the Hodge bound (b3) and on E5/F5, which are not in this directory.
- Section 6's U(1) value 0.41 is a continuum sketch. The finite-beta sentence is source-claims, as labeled.
- Section 6's appeal to "thresholds tend to zero" for every positive mass and overlap is a citation of R552bg (5), not a proof for these certificates.
- Section 7's `m w l >= 3.2` and `>= 2.4` are one-line translations through `kappa ≈ mu`. The exact product conditions (7.1) are proved.
- Section 5's numerical thresholds and the phrase "the least of the others is 1.00573" go beyond what I re-ranked. I did prove that every box of at most 749 blocks outside (a) and (b) has gamma > 1, and that `6×6×5×4` itself is about 1.00573.
- Item 4 of the result list equates linear-test constants with gates through YM-R552ir 4.1. I read that argument (second quantization of the conditional expectation, and the gap sitting on the first chaos) and did not re-check the clipping from linear tests to bounded tests.
- No statement about the Wilson law, the induced law, or the native law was verified. The note already withholds those labels. They should stay withheld.

## What this review did not reach

- Section 5: the `t*` table, the claim that adding smaller boxes does not change the cube threshold, and the block-count thresholds 1.0097, 0.9998, 0.981 and 0.9646.
- D1, D2, E5 and F5.
- The 401 symmetry classes of YM-NA1, beyond the full power set of `{0,1}^4` and the crossing search above.
- A full proof of the relative Hodge bound on the cross-section, and a rebuilt indexing of the `h` versus `h+1` separation.
- Convergence of lattice Dirichlet Green functions under the limits in Theorem 2.1(c).
- The numerical containment `J/4 ⊂ J/3` for small windows in the interior-test transfer.
- YM-CMV7root and the native-law hypotheses behind `m_*`.
- Any lattice measurement. None was launched.

## Programs

All four are in this directory, compiled with `rustc -O --edition 2021` and overflow checks, standard library only.

- `verify_star.rs` solves the five certificates from the weights and atoms.
- `verify_poly.rs` checks the polynomial identities, the coefficient certificate of power 13, and `G-hat`.
- `verify_comb.rs` checks every subset of `{0,1}^4` and the crossing search.
- `verify_bounds.rs` checks the gamma sample, the 59-shape census, the Section 6 and Section 7 inequalities, and records a floating-point scan of the (b2) site bound.
