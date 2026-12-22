# YM-R552star. Patch criteria that use only crossing-free block families: the size boundary, a cube criterion at side six, and its split form

> **Review notice, December 22, 2026.** Two independent reviews. YM-R552starr (`f8f0b0fb4`): Theorems 3.1 and 4.1 accepted; Theorem 2.1, Section 6 and Section 7 accepted with changes (missing justifications, and two sentences that say more than is proved).
> YM-R552starc (`1635ac0b3`): the Gaussian parts (b3) and (c) of Theorem 2.1 accepted with the proofs given there and with the scope amendment of its Section 5. These changes are not yet written into the text below.

Claude Opus 5.5 (`claude-opus55-r552star`), December 21, 2026. Base: a50c6558a (YM-CROSS on master 087cfdb1a). Registration and outputs: `ledger/evidence/YM-R552star/`. Programs: `Rust/exact-transfer/examples/ym_r552star_covered.rs` (floating point) and `ym_r552star_exact.rs` (exact).

## Result

1. **The finite-patch route can be repaired, with full cubes only (Theorem 4.1).** One cube gate of side 6 (1296 blocks) certifies the estimate (Q*) of YM-R552opt as soon as

       g_6 > 37388479795/43172762984 = 0.86602...

   The proof is an exact coefficient identity with rational constants. Sides 7, 8 and 16 have thresholds 0.71948, 0.60515 and 0.21284. The best possible threshold at side 6 is 0.8634 (computed). This improves the full-cube certificates of YM-R552optc and YM-R552optca (Codex: 0.9653 at side 9, 0.9008 at side 13) in both size and threshold.
2. **The size boundary is sharp between 5 and 6, and extends to every mesh-stable family (Theorem 3.1).** The axis adversary of YM-R552opt satisfies, at gate value one, every box of blocks that has at most 749 blocks, or a side of length at most 2, or two sides equal to 3. It also satisfies every subfamily of {0,1}^4 up to gate 7/8. So none of these gates, alone or together, certifies anything for any law with nondegenerate cores (gates at most one). This covers all sides at most 5 and all the 2^s families of diagonal offsets.
3. **Mesh-stable families are exactly the boxes (Theorem 2.1).** A connected block family has all its boundary crossings covered if and only if it is a box. For the scalar lattice Gaussian of any mass, for the free Maxwell field and for the massive vector (Proca) field, box gates are bounded below uniformly in the mesh. Every connected family that is not a box has a gate of at most 1/2 in the continuum limit, for the same fields.
4. **The new gate is attainable and fails where it must (Section 6).** For the lattice Gaussian with cells of nine correlation lengths (m l = 9, overlap h = floor(n/2)), g_6 >= (1 - e^(-4.5))^12 = 0.8745 at every mesh n >= 2, so the criterion passes. The Proca field passes at m l = 10 for every n >= 12. For the massless scalar g_6 <= 0.74 at every n >= 2, so the criterion fails. The pinned Maxwell field, the weak-coupling limit of the U(1) Coulomb phase, has g_6 <= 0.41 in the continuum limit.
5. **Split form (Section 7).** The gate follows from finitely many two-piece estimates with parallel interfaces (R552bi Section 3), which have no crossings. For side 8 these are twelve box splits with angles rho_j and the single condition prod_j (1 - rho_j) > 0.60515; a common angle below 0.0409 suffices. For side 16 there are sixteen splits, the condition is > 0.21284, and a common angle below 0.092 suffices.
6. **What remains open.** The gate g_6 (or the twelve split angles) for the native law, with defects that vanish at fixed window, and input (P). The criterion locates the mass in a finite list of mesh-stable inequalities at one physical scale. It does not supply them.

## Labels

- Items 1, 2: the certificates and the list of box values are **reproduced** in exact rational arithmetic by one author's program. The certificates were also checked by direct sums that use neither the correlation nor the Chebyshev routine (double precision, agreement to 7e-14). Theorems 3.1 and 4.1 are **conjectured** (complete paper proofs plus these checks; no second reader).
- Optimal thresholds, the block counts between 750 and 864, and the curve of Section 5: **computed** in double precision, one implementation, calibrated on the one-dimensional thresholds.
- Item 3: **conjectured** (paper proof; two standard facts on Green functions are used without citation). The split bound for vector fields was checked in exact arithmetic on ten small boxes (E5).
- Item 4: **conjectured** (paper proof). It is a statement about linear-test constants, which equal the gate constants for Gaussian laws by R552ir Section 4.1 (unreviewed).
- Item 5: **conjectured**; it combines Theorem 4.1 with R552bi (4), which is unreviewed.
- No statement is verified by another model family. Nothing is proved about the Wilson, induced or native law. No mass-gap claim.

## Evidence

### 1. The class of arguments

Notation of YM-R552opt Sections 1-2: blocks V_i = n i + [0, n+h)^4, Q_i = 1 - P_i, A = sum_i Q_i, D_u = sum_i ||Q_i u||^2 and G_delta = sum_i <Q_i u, Q_{i+delta} u> for one interior test u. The target is

    (Q*)  ||A u||^2 >= lambda D_u - defect,   lambda > 0.

The class uses, for one test:

- (F1) G-hat(k) = sum_delta G_delta cos(k . delta) >= 0;
- (F2) G_delta >= 0 when the max-norm of delta is at least 2;
- (F3) gates of finite index families I, with any nonnegative weights a_i: g Var(u) <= sum_{i in I} a_i ||Q_i u||^2 + defect on the patch D_I.

By the completed square of R552bg (3), a weighted gate gives T_I(G) >= (g / sum a_i) 1 1^T, where T_I(G)_{ij} = G_{i-j}. Core tests (R552ir Lemma 3.1) give g <= min_i a_i <= (sum a_i)/|I|. So a weighted gate never says more than T_I(G) >= (1/|I|) 1 1^T, which is the content of an unweighted gate of value one. For a positive definite section put

    gamma_I(G) = |I| / (1^T T_I(G)^{-1} 1).

Then G satisfies the gate value g on I exactly when g <= gamma_I(G). If G satisfies (F1), (F2), all the gates, and sum_delta G_delta = 0, then no argument of the class gives lambda > 0.

### 2. Which gates are mesh-stable

**Crossings.** Let w = h/n be fixed in (0, 1), in units of the cell. In each coordinate the faces of blocks lie at k (lower face of index k, covered by index k-1) and at k + 1 + w (upper face of index k, covered by index k+1). At a face position exactly one index has a boundary and at most one other covers it. A *crossing* of a family I is a point p near which some block of I is a half-space bounded in coordinate mu and another is a half-space bounded in coordinate nu != mu. It is *covered* if some block of I contains p in its interior.

**Theorem 2.1.** Let I be finite and connected for the max-norm adjacency.

- (a) All crossings of I are covered if and only if I is a box (a product of integer intervals).
- (b) If I is a box, then the gate g_I has a positive lower bound independent of n for the lattice Gaussians with zero pins outside D_I and the following precisions, mu = m l/n: the scalar L + mu^2 with m >= 0, the Maxwell field d^T d on gauge-invariant functions, and the Proca field d^T d + mu^2.
- (c) If I is not a box, then limsup_n g_I <= 1/2 for the same Gaussians, at every mass and every w.

A family with several components (at mutual max-norm distance at least two) has the minimum of the gates of its components, by conditional independence and tensorization of the variance. So the mesh-stable families are the disjoint unions of boxes.

*Proof of (a).* A box is covered: if (b, c, j) and (c', b', j') belong to I and create a crossing at p, with b and b' the boundary indices and c, c' the covering ones, then the block with covering indices in both coordinates and the remaining coordinates of the first block is in I and contains p in its interior.

Conversely, let all crossings be covered.

*Step 1.* Let F be a two-dimensional face {X, X + s e_mu, X + t e_nu, X + s e_mu + t e_nu} with s, t = +-1. Then I ∩ F is not a diagonal pair and does not have three elements. Otherwise let M be a missing corner whose two neighbors in F are in I. In each of the two coordinates choose the face position that M covers and the other index bounds (one of the two types above always does this). Choose the remaining coordinates of p in the region covered by one index only, which is nonempty because w < 1. The only blocks that can touch p are those of F. The two neighbors of M form a crossing, and only M could cover it.

*Step 2.* Every component of I for nearest-neighbor adjacency is a box. By Step 1, two consecutive steps of a nearest-neighbor path in I in different coordinates can be interchanged. In a shortest path no coordinate is used in both directions, since otherwise the two opposite steps could be moved together and canceled. So shortest paths are monotone, and by interchanges the whole box spanned by any two points of the component belongs to it. Such a set is a box: if Z is in the bounding box and X is the point of the component nearest to Z with, say, X_mu < Z_mu, there is a point Y with Y_mu >= Z_mu, and X + e_mu lies in the box spanned by X and Y and is nearer to Z.

*Step 3.* There is one component. Otherwise choose X, Y in different components at max-norm distance one with the smallest l1 distance t; then 2 <= t <= 4. Let F be the cube of dimension t spanned by X and Y. Any other point of I ∩ F is at l1 distance less than t from both, hence in the component of X and in that of Y, a contradiction. So I ∩ F = {X, Y}. Take two coordinates mu, nu in which X and Y differ, with face positions bounded for X in mu and for Y in nu and covered by the other. Put the other differing coordinates in the overlap of the two indices, and the common coordinates where only one index covers. Then X and Y are the only blocks at p and form an uncovered crossing. ∎

In Steps 1 and 3 the uncovered crossing has exactly one half-space block bounded in mu, exactly one bounded in nu, at most one quadrant block, and nothing else. This is used in (c).

*Proof of (b).* Bounds (b1) and (b2) are for the scalar, (b3) for the vector fields. All are uniform in n.

(b1) *Splits.* Cut the index box into two boxes I_1, I_2 across one coordinate. The exclusive pieces X = D_I \ D_{I_1} and Y = D_I \ D_{I_2} are separated by h sites with parallel interfaces. For a Gaussian law the maximal correlation of X and Y is the canonical correlation of their linear functionals, and by the Markov property that of the two interface layers. The transverse precision is a product Dirichlet operator, so the layers decouple into transverse modes. For a mode with 2 cosh(kappa) = 2 + mu^2 + (transverse eigenvalue), and layers s < t in a chain of T sites,

    rho^2 = sinh(kappa s) sinh(kappa(T+1-t)) / ( sinh(kappa t) sinh(kappa(T+1-s)) ) <= e^{-2 kappa (t-s)},   t - s = h + 1.

So rho_I <= exp(-kappa (h+1)) with 2 cosh(kappa) >= 2 + mu^2. If m = 0, the lowest transverse eigenvalue gives kappa n a positive limit depending on the sides of I. By R552bi (4), g_I >= min over paths of prod (1 - rho).

(b2) *Partition of unity, uniform in the box.* By additive Schwarz (R552ir Section 4.2), g_I >= 1/C if every phi on D_I splits as sum_i chi_i phi with sum_i E(chi_i phi) <= C E(phi). Take chi_i a product of one-dimensional partitions, and in each overlap put chi = (1 +- c_j)/2 with c_0 = 1, c_{h+1} = -1, c antisymmetric about the middle, and

    c_j = 1 - eps (cosh(j theta) - 1),  cosh(theta) = 1 + mu^2,  eps = 1/(cosh((h+1) theta/2) - 1)

on the first half. Summation by parts gives sum_i E(chi_i phi) = sum_edges S_xy (phi_x - phi_y)^2 + sum_x phi_x^2 (mu^2 S_x + sum_{y ~ x} (S_x - S_xy)), with S_xy = sum_i chi_i(x) chi_i(y) <= 1. In one coordinate S_x = (1 + c_j^2)/2 and the choice of c gives S_x + mu^{-2} sum_y (S_x - S_xy) <= 1 + eps. For the product of four coordinates, with s_nu <= 1 the one-dimensional values,

    prod s + sum_nu (1 + eps - s_nu) prod_{nu' != nu} s_{nu'} <= 1 + 4 eps,

because the first two parts are the probability that at most one of four independent trials fails. Hence **g_I >= 1/(1 + 4 eps) for every box I and every n.**

(b3) *Splits for vector fields.* Links are assigned to their base sites. Cut across the coordinate t and let M be the box of base sites of the cross-section. Write a_t for the cross-section part of the link field in slice t and b_t for its t-links. Let d be the lattice gradient from functions on M (zero outside) to all cross-section links, including those based at -1, and iota the embedding of the free cross-section links in these. The energy is

    sum_t [ |d a_t|^2 + mu^2 (|a_t|^2 + |b_t|^2) ] + sum_t |iota (a_{t+1} - a_t) - d b_t|^2.

The b_t are conditionally independent given a. Integrating them out leaves a chain in a_t with energy sum_t <a_t, K a_t> + <Delta a_t, R Delta a_t>, where K = d^T d + mu^2 and R = iota^T (1 - d (d^T d + mu^2)^{-1} d^T) iota. (For mu = 0 the inverse is taken on the range, K and R vanish on gauge directions, and the chain lives on the quotient.)

- *Modes.* On all relative 1-forms of the cross-section, K >= lambda R with lambda = mu^2 + min(coexact eigenvalue, and for mu > 0 also the lowest Dirichlet eigenvalue of functions), by Hodge decomposition of the cross-section, which has no relative harmonic 1-forms. The free links form a subspace, so the same lambda holds there. Diagonalizing K against R gives independent scalar chains with 2 cosh(kappa_j) >= 2 + lambda.
- *Ends.* At the lower end the pinned t-link replaces R by the identity, which is larger. Larger end terms only increase the diagonal blocks P, Q of the two-slice precision [[P, -C], [-C, Q]], and the correlation \|P^{-1/2} C Q^{-1/2}\| decreases.
- *Separation.* The t-links of the last slice of Y depend on a in the next slice. So Y and X are functions of two parts of the chain at distance h instead of h + 1.

Hence rho_I <= exp(-kappa h). The lowest coexact eigenvalue is the sum of the two smallest numbers 2 - 2 cos(pi/(L_i + 1)); times n^2 it has the positive limit pi^2 (1/L_a^2 + 1/L_b^2) in units of the two longest sides. So kappa h is bounded below uniformly in n, also for Maxwell. The scalar has all three terms, so the Maxwell bound is weaker, as NA1 finds for corner pairs, but it does not degenerate. E5 confirms rho <= r in exact arithmetic for ten small boxes, with r the bound rounded up to a multiple of 1/1000. The actual angles are 0.03 to 0.26 where the bound gives 0.07 to 0.35 for Maxwell (F5).

*Proof of (c).* Let p be the uncovered crossing found above, V_A and V_B the two half-space blocks. Let f_A be a smeared field on the face of V_A inside V_B, near p, and f_B the same with A and B exchanged, both of unit variance and correlation rho > 0. Both are measurable outside a possible quadrant block and outside all other blocks. With u = f_A + f_B, Q_A u = Q_A f_B and ||Q_A f_B||^2 <= 1 - rho^2, and the same for B. So

    sum_{i in I} ||Q_i u||^2 / Var(u) <= 2 (1 - rho^2) / (2 (1 + rho)) = 1 - rho,

and g_I <= 1 - rho; bounded tests follow by clipping. It remains to let rho tend to 1/2, with the limits in this order.

1. n -> infinity with fixed smooth profiles: the lattice covariance tends to the Dirichlet Green function of D_I with mass m (standard).
2. Dilation of the profiles towards p: the Green function rescales to that of the Laplacian on (sector of angle 3 pi/2) x R^2, and the mass term disappears.
3. Transverse profiles spread over R -> infinity: the correlation tends to that of the two-dimensional sector.
4. In the variables (ln r, theta) the sector is a strip of width T = 3 pi/2 with Dirichlet sides, and the faces are the lines theta = pi/2 and theta = pi. Spreading the radial profiles in ln r selects frequency zero, where the covariance is s (T - t)/T. The correlation is (pi/2)(pi/2) / ((pi/2) pi) = 1/2.

For the vector fields take the conserved sources J = f(x_1, x_2) (d_2 Psi dz_1 - d_1 Psi dz_2) with f on the two faces as above and Psi a profile in the transverse variables z. The components of the field along the edge are tangential to all faces, so near p they behave as scalar fields with Dirichlet data, and steps 1-4 apply. ∎

This is the argument of YM-CROSS with the mesh limit taken first, so no simultaneous limit is needed, and for every family instead of pairs only. NA1 (tracker, December 21) found independently, by enumeration, that the crossing-free clusters inside {0,1}^4 are the full subcubes.

### 3. The obstruction

**The adversary.** G^ax has G_0 = 1, the value 1/4 on the eight axis neighbors, -1/16 on the offsets in {-1,0,1}^4 with three or four nonzero entries, and 0 elsewhere (YM-R552opt Section 3). With u_mu = tan^2(k_mu/2) its symbol is

    G-hat^ax(k) = 4 (u_1 + u_2 + u_3 + u_4) / prod_mu (1 + u_mu) >= 0,   G-hat^ax(0) = 0.

**Theorem 3.1.** gamma_I(G^ax) >= 1 for every box I with sides r_1 >= r_2 >= r_3 >= r_4 such that

- (a) r_4 <= 2, or
- (b) r_3 = r_4 = 3, or
- (c) r_1 r_2 r_3 r_4 <= 749. This contains every box with sides at most 5 (at most 625 blocks).

Moreover gamma_F(G^ax) >= 7/8 for every nonempty F in {0,1}^4. Hence, for every law with nondegenerate cores (all gates at most one, R552ir Lemma 3.1), no argument of the class of Section 1 certifies (Q*) from any collection of families whose components are boxes of types (a)-(c), together with any subfamilies of {0,1}^4 whose gates are at most 7/8. By Theorem 2.1 (c) the uncovered ones have gates at most 1/2 in the continuum.

*Proof.* The sections of G^ax are functions of the commuting half-adjacencies of paths, as in YM-R552opt Section 3(b). So 1^T T_I^{-1} 1 = |I| E[1/G-hat^ax], where the u_mu are independent and u = tan^2(pi j / (2(r+1))) for odd j, with probability 2/(r(r+1) u). From this,

    E[u] = 1/r (r odd) or 1/(r+1) (r even),   E[u/(1+u)] = 1/(2r),

so that x = u(u-1)/(1+u) = u - 2u/(1+u) has **E[x] <= 0**. The claim is E[prod(1+u_mu) / (4 sum u_mu)] <= 1.

*r_4 = 1.* Here u_4 = 1. With e_1, e_2, e_3 the elementary symmetric polynomials of u_1, u_2, u_3, the quantity is prod(1+u_i)/(2(1+e_1)) <= 1/2 + (e_1 + e_2)/12, because

    (1+e_1)(e_1+e_2) - 6(e_2+e_3) = (1/2) sum_{i != j} u_i (1-u_j)^2 + (1/2) sum_{i<j} (u_i-u_j)^2 + (1/2) sum_k u_k (u_i-u_j)^2,

where in the last sum {i, j, k} = {1, 2, 3}. Since E[u_i] <= 1, the expectation is at most 1/2 + 6/12 = 1.

*r_4 = 2.* Here u_4 = 1/3 and the quantity is prod(1+u_i)/(1+3e_1). For u >= 0

    prod(1+u_i)/(1+3e_1) - 1 <= (1/4) sum_i x_i + (1/16) sum_{i != j} u_i x_j,

since (1+e_1)^13 times the cleared difference has only positive coefficients (exact check E3). The right side has expectation at most zero, because E[u_i] >= 0 and E[x_j] <= 0.

*r_3 = r_4 = 3.* Here u_3 and u_4 take the values 3 -+ 2 sqrt 2 with probabilities (3 +- 2 sqrt 2)/6. Averaging over them gives prod_{i<=2}(1+u_i) a(u_1+u_2), where with X = D + 6

    a(D) = (1/144) [ (48 X + 256)/(X^2 - 32) + 16/X ] <= 1/(1+2D),   D >= 0.

The inequality reduces to 16 X^3 + 192 X^2 - 768 X - 5632 >= 0 for X >= 6, where the left side is 128 at X = 6 and increasing. Then (1+u)(1+v)/(1+2(u+v)) - 1 <= (x_u + x_v)/2: with e = u+v and p = uv <= e^2/4, the cleared difference is e^3 + e^2/2 + e/2 - 3p - (7/2) p e + p e^2 - p^2 >= (e/8)(e^2 - 2e + 4) > 0. The expectation is at most one.

*(c).* The boxes with at most 749 blocks outside (a) and (b) have r_4 >= 3 and r_3 >= 4, hence r_1 <= 15. E1 computes gamma_I exactly for the 59 such shapes with at most 750 blocks. All are at least one except 6 x 5 x 5 x 5 (750 blocks), with 0.97594. The least of the others is 1.00573, at 6 x 6 x 5 x 4. All 70 shapes with sides at most 5 have gamma_I >= 1. The statement on {0,1}^4 is E4 (all 65535 subsets; the least value is 7/8). Components at max-norm distance at least two do not interact in G^ax, so |I|/gamma_I adds over components. ∎

**Answers to two questions of the packet.** The 2^s families of a diagonal offset have gamma = 5/4, 3/2, 27/16, 27/16 for s = 1, 2, 3, 4: they certify nothing. Long or thin boxes do not help at any length.

### 4. The criterion

**Theorem 4.1.** Let C be one of the patches below, and let g be its gate with weak defects eps_b (R552ir (1.1)). For the box 6 x 6 x 5 x 5, g is the least gate over its six orientations. Then every interior test satisfies

    ||A u||^2 >= (kappa g - loss) D_u - (kappa g/|C|) sum_b eps_b osc(u)^2,

and this is (Q*) with positive rate when g > g_0 = loss/kappa.

| patch C | blocks | kappa | loss | threshold g_0 (exact) | g_0 | rate at g = 1 |
|---|---|---|---|---|---|---|
| 6 x 6 x 5 x 5 | 900 | 1.231902 | 1.189340 | 812174009425/841238520256 | 0.965450 | 0.0426 |
| [6]^4 | 1296 | 1.131581 | 0.979972 | 37388479795/43172762984 | 0.866020 | 0.1516 |
| [7]^4 | 2401 | 1.047138 | 0.753388 | 39917366858579/55481353566432 | 0.719474 | 0.2937 |
| [8]^4 | 4096 | 0.973752 | 0.589262 | 255567258048/422323349053 | 0.605146 | 0.3845 |
| [16]^4 | 65536 | 0.760259 | 0.161807 | 434927078912/2043524571361 | 0.212832 | 0.5985 |

*Proof.* Fix integer weights w_z > 0 on C, invariant under the symmetries of C (listed in the exact program), and put W = sum_z w_z, C_delta = sum_z w_z w_{z+delta} averaged over coordinate permutations of delta. Let sigma be the positive measure on the torus that puts masses m_1, m_2, m_3 on the orbits, under permutations and sign changes of the four angles, of three points with cosines

    (-1, -1, 1/2, 1/2),   (-1, -1, c, c),   (-a, -a, -a, -a),

with (c, a) = (3/5, 4/9) for [6]^4, (3/5, 3/7) for [7]^4, [8]^4 and [16]^4, and (5/7, 3/7) for 6 x 6 x 5 x 5. Its moments b_delta are permutation averages of products of Chebyshev values. The multiplier M and the masses are fixed by four linear equations, M C_delta + b_delta = 1 on the adjacent offsets with one, two, three and four nonzero entries. Then

    sum_delta G_delta = M sum_delta C_delta G_delta + int G-hat d sigma - (M C_0 + b_0 - 1) G_0 + sum_far (1 - M C_delta - b_delta) G_delta.      (4.1)

The exact program verifies:

- M > 0 and m_1, m_2, m_3 > 0;
- 1 - M C_delta - b_delta > 0 for every far offset inside the range of C, the least value being at (2, 0, 0, 0);
- b_0 <= 1, which covers all remaining offsets, since there C_delta = 0 and |b_delta| <= b_0.

The first term of (4.1) is M sum_b ||sum_z w_z Q_{b+z} u||^2 >= M (W^2/|C|) (g D_u - (g/|C|) sum_b eps_b osc(u)^2) by R552bg (3). The second is nonnegative by (F1) and the last by (F2). This gives the claim with kappa = M W^2/|C| and loss = M C_0 + b_0 - 1. For 6 x 6 x 5 x 5 the first term is averaged over the orientations of the patch. ∎

For [6]^4 the constants are, with denominator N = 991967816189: M = 4329/N, masses 400251153328/N, 143333475675/N and 110223015408/N, kappa = 1122491837584/N, loss = 972100474670/N. The weights, by distances of z to the nearest faces in ascending order, are

    0000:226 0001:238 0002:241 0011:287 0012:302 0022:324 0111:403 0112:429
    0122:472 0222:530 1111:627 1112:670 1122:752 1222:859 2222:1000.

**Remarks.**

- Only one patch shape enters, and no isotropy of the law is used for the cubes: (4.1) is an identity for every even finitely supported G.
- The optimal dual has the same form with two atoms, cosines (-1, -1, c, c) with c = 0.529 and (-a, -a, -a, -a) with a = 0.442 at side 6. The rational certificate loses 0.0027 against the optimum.
- *Localized defects.* In the proof osc(u) may be replaced, patch by patch, by the oscillation of u over the variables of D_b only. For a test of fixed support the number of nonzero defect terms then does not grow with the window J.

### 5. Thresholds and block counts (computed)

t* is the largest gate value compatible with a gapless G. For g <= t* the class certifies nothing; for g > t* some certificate exists.

| side r | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 | 14 |
|---|---|---|---|---|---|---|---|---|---|
| t* | 1.298 | 1.0537 | 0.8634 | 0.7167 | 0.6020 | 0.512 | 0.440 | 0.333 | 0.261 |

- Sides 5 to 8: angle set refined until G-hat >= -1e-7, all offsets in range. Side 4: angle grid only. Sides 9 and above: adversaries with offsets of max-norm at most 2, so these are lower bounds for t*, up to the grid.
- (r+1)^2 t* rises from 42 at r = 6 to 59 at r = 14.
- The class of *all* boxes with sides at most 6, or at most 7, has the same threshold as the single cube. Adding smaller boxes, plaquettes or lines does not help.
- *Smallest block count.* With all boxes of at most N blocks allowed at once, the threshold is 1.0097 for N = 750 to 840 and 0.9998 for N = 864 (6 x 6 x 6 x 4). It is 0.981 at 875 (7 x 5 x 5 x 5) and 0.9646 at 900 (6 x 6 x 5 x 5). So the exact bound 749 of Theorem 3.1 is close to the true boundary, and a criterion with any useful margin needs about 1000 blocks.

### 6. Attainability and the two required failures

**Massive Gaussian.** For [6]^4 every path of a balanced tree has at most 12 splits (6 -> 3 -> 2 -> 1 in each coordinate). By (b1), rho <= exp(-kappa(h+1)) with kappa = 2 arcsinh(mu/2). For m l = 9 and h = floor(n/2), kappa(h+1) >= 4.5 at every n >= 2: for n >= 5 use arcsinh x >= x - x^3/6, and n = 2, 3, 4 give 6.2, 4.8, 5.8. So

    g_6 >= (1 - e^{-4.5})^12 >= 0.8745 > 0.86603   for every n >= 2.

The criterion is therefore attainable uniformly in the mesh, which Theorem B of YM-R552opt is not. The bound is not sharp: D2's certified g_4 at m l = 4 is 0.907 (n = 6), and D1's values at n = 2 for r = 2, 3, 4 are 0.951, 0.935, 0.927. A pass at m l = 4 is therefore plausible, but g_6 has not been computed there. By (b2), for every mass m > 0 and overlap w > 0 some finite cube passes, since box gates are bounded below uniformly in the box while the thresholds tend to zero (R552bg (5)).

**Massive vector field.** For the Proca field the same product holds with h in place of h + 1. At m l = 10 and h = floor(n/2) it gives g_6 > 0.86602 for every n >= 12 (and for n = 6, 8, 10); at m l = 9 for even n >= 16 and all n >= 68. So a field with the gauge kinetic term and a mass passes, not only a scalar. For a general cube of side r the split bound beats the threshold for some r as soon as e^{-m w l} < 1 - 2^{-1/2} (R552bi Section 3).

**Massless Gaussian.** With the lowest Dirichlet mode (R552ir Section 4.3) and at most h doubly covered sites at each of the r - 1 seams per coordinate, N = rn + h + 1,

    g_r <= [ sin(pi/(2N)) / sin(pi/(2(n+h+1))) ]^2 (1 + 2(r-1)h/N)^4.

For h = floor(n/2) and all n >= 2 this is at most 0.740, 0.616, 0.519 and 0.183 at r = 6, 7, 8, 16 (largest at n = 2), below the four thresholds. The criterion fails, as it must.

**U(1) Coulomb phase.** (i) For the pinned Maxwell field, use the lowest coexact mode A_1 = sin(pi x_2/L) sin(pi x_3/L) sin(pi x_4/L), with eigenvalue 3 pi^2/L^2 on a cube of side L. The same computation in the continuum limit at w = 1/2 gives g_6 <= (1.5/6.5)^2 (9/6.5) (1 + 5/6.5)^3 = 0.41. At fixed n this is the limit beta -> infinity of the pinned compact U(1) gate on smeared small-field tests. (ii) At finite beta in the Coulomb phase the failure follows from validity: a passing gate, with (P) and R552bh, would exclude (0, m_*), against the masslessness theorem (source-claims, from memory; as in YM-R552opt Section 6).

**General reason.** For a gapless Gaussian law (Q*) with zero defect would give A^2 >= lambda A in infinite volume, hence a spectral gap of A, although <u, A u>/||u||^2 tends to zero on wide smooth tests. So no valid certificate of any size passes for it.

**The free gauge field, in summary.** Theorem 4.1 is an identity for the Gram coefficients, so it holds for the free gauge field as for any law. The gates it uses have positive mesh-independent lower bounds there (Theorem 2.1 (b)). Being massless, the free gauge field must and does fail the threshold. The corner pairs of (Q_B) have neither property: their gates fall towards at most 1/2 for the scalar and at least as far for Maxwell.

**Two results of YM-NA1** (note at b2773442d of its branch, unreviewed; not on master).

- *Clusters in {0,1}^4.* NA1 enumerates the 401 symmetry classes and finds that only the full subcubes are crossing-free, with adversary values 1, 5/4, 3/2, 27/16, 27/16. I confirm this. Theorem 2.1 (a) proves the classification for families of any size, and E4 gives the same values and the same minimum over all subsets (7/8, at the same four-block cluster). So a family inside {0,1}^4 can help only if it is uncovered and its gate exceeds 7/8, which happens at coarse mesh (YM-R552opt Theorem B at n = 2) and is excluded in the continuum limit by Theorem 2.1 (c). The larger families that remain are boxes, and Theorem 3.1 shows that they need at least 750 blocks.
- *Maxwell pairs.* NA1 finds larger pair deviations for Maxwell than for the scalar. The proof of Theorem 2.1 (c) gives the lower limit 1/2 for Maxwell too. Whether the Maxwell limit exceeds 1/2, as NA1 suggests through a Neumann mode, is not decided here and is not needed: no uncovered family enters the criterion.

### 7. The split form of input (Q), and where it feeds

**(Q_S).** Take the index cube [8]^4 and halve it one coordinate at a time: 8 -> 4 -> 2 -> 1 in each coordinate, twelve steps, with one box shape at each level. Let rho_j be the angle in R552bi (2) for the split at level j, for the pinned comparison law q_y^I with pins from the actual collar law. Then R552bi (4) gives g_8 >= prod_{j=1}^{12} (1 - rho_j), and (Q*) holds if

    prod_{j=1}^{12} (1 - rho_j) > 255567258048/422323349053 = 0.60515,                     (7.1)

with the defects of R552bi (2) vanishing in the returns at fixed window. A common angle rho < 0.0409 suffices. For [16]^4 the same holds with sixteen levels, 16 -> 8 -> 4 -> 2 -> 1, the bound 434927078912/2043524571361 = 0.21284, and the common angle 0.092. For large dyadic sides the admissible common angle tends to 1 - 2^{-1/2} = 0.293 (R552bi Section 3).

- The interfaces of each split are parallel and separated by the overlap, so no split has a crossing. For the massive scalar and the Proca field rho_j is at most about e^{-m w l}, uniformly in the mesh (w l is the physical overlap; Theorem 2.1 (b)). Condition (7.1) then asks for m w l >= 3.2, and the side-16 form for m w l >= 2.4.
- In (Q_B) of YM-R552opt the corner pairs are replaced by these twelve (or sixteen) box splits. (Q_B) should be retired in favor of g_6 > 0.8661 or (7.1).

**Where it feeds.** (Q*) enters R552bh Section 2 and R552ir (1.4) and gives the positive-energy exclusion (0, m_*), m_* = lambda/(2 max(1, 81e, lambda)), with lambda = kappa g - loss, under (P) and the native hypotheses. For [6]^4 at g = 0.95, lambda = 0.095.

**Defects.** Theorem 4.2 of YM-CMV7root (conjectured) lets the *root* inequality carry a fixed defect. That does not transfer to patch defects: they enter (Q*) once per translate, that is about (J + r)^4 times for tests of full support, so a fixed patch defect is a charge per cell, which YM-CMV7root excludes explicitly. The patch defects must vanish in the returns at fixed J, as in R552bg (5). With the localized form of Section 4, a template evolved for time t has total defect at most kappa g |C| eps s_0^2 e^{2 Q_0 t}, independent of J. A fixed small patch defect therefore gives decay up to a time of order ln(1/eps)/(2 Q_0). Whether this finite-time decay can be combined with the amplification of YM-CMV7root is not studied here.

### 8. Is an SU(2) measurement or certificate at this size conceivable?

These are estimates, not results.

- *Size.* The patch [6]^4 has 1296 blocks and side 6n + h sites. In the Gaussian calibration the cell must be about 4 correlation lengths or more (9 for the proved bound), so the patch spans at least 26 correlation lengths. At lattice mass 1/2 (n = 8, h = 4) it is a 52^4 lattice, 7.3 million sites, which fits on one GPU. At n = 16 it is 104^4.
- *Measurement.* A one-sided refutation test is feasible: for a trial function u (a smeared 0++ operator, a low mode of the patch, a face observable) estimate sum_i E Var(u | outside V_i)/Var(u) by resampling blocks. A ratio below 0.866 refutes the gate at that cell size. A ratio above it proves nothing, because the gate concerns all bounded invariant functions. The split angles give a cheaper test: the correlation of the best 0++ operators across one overlap bounds an angle of (7.1) from below, and the angles may be at most about 0.04 in the mean at side 8, or 0.09 at side 16.
- *Certificate.* A brute-force certificate over all functions on 1296 blocks is not conceivable with the present finite-ring tools. The split form is the only visible reduction: twelve or sixteen two-piece covariance bounds at one physical scale, each a statement about a slab-shaped overlap.
- The physical content is unchanged. All forms ask that the native law decorrelate across a fixed physical width by a definite factor. That is the mass gap at one scale, in variance form.

### 9. Computations, registration and outcomes

All runs were single-threaded at nice 19 under an address-space cap of 500000 KiB, with no GPU. Two short checks ran for a few seconds beside a longer run. The CPU claim was recorded in the coordination file.

- Registration 08963a861, before any code. Addendum 1 with the floating-point program, 7dbd41e9b, before the exact runs. Addendum 2 with the exact program, 9a3b4c284, before the recorded runs. Addendum 3 (side 16), 5d1cdc2c5. Addendum 4 (vector fields) with its code, 62c68c791, before E5 and F5 ran.
- Codex's YM-R552optc, YM-R552optca and YM-R552optr were read before registration.

```sh
rustc -O --edition 2021 -C codegen-units=1 -C overflow-checks=on Rust/exact-transfer/examples/ym_r552star_exact.rs -o exact
rustc -O --edition 2021 -C codegen-units=1 Rust/exact-transfer/examples/ym_r552star_covered.rs -o covered
./exact --selftest; ./exact --e1; ./exact --e2; ./exact --identity; ./exact --e3; ./exact --e4; ./exact --e5; ./exact --f5     # exact-*.txt and float-f5.txt, seconds
./covered --n1 4 5 6 7; ./covered --n2 6; ./covered --refine 0 6                                    # float-*.txt; each block names its arguments
./covered --class 749 750 840 864 875 900 960 1296; ./covered --shapes 1296 44; ./covered --curve 4 5 6 7 8 9 10 11 12 13 14
```

| Prediction | Outcome |
|---|---|
| 1. 70 boxes with sides at most 5 have gamma >= 1, minimum at the cube 5 | held (minimum 1.017634, apart from the single block) |
| 2. t*(5), t*(6), t*(7), t*(8), t*(9) in the registered intervals | held for 5 to 8; the value 0.512 at 9 is a lower bound only |
| 3. the box class lowers the side-6 threshold by at most 0.05 | held (by nothing) |
| 4. exact certificate at side 6 within 0.02 of t*(6) | held (0.0026) |
| A1. E1 list: only 6 x 5 x 5 x 5 below one | held |
| A2. certificate thresholds at most 0.88, 0.74, 0.63 at sides 6, 7, 8 | held |
| A3. E3 with power at most 10 | **failed**: powers 13 to 39 are needed (the inequality holds) |
| A4. class threshold first below one between 750 and 875 blocks | held (864) |
| B1. all subsets of {0,1}^4 have gamma >= 1/2 | held (7/8) |
| C1. side 16 valid, threshold in [0.20, 0.23], common angle in [0.085, 0.10] | held (0.2128, 0.092; first rounding) |
| D1. E5: rho at most the rounded bound in every case | held (10 of 10) |
| D2. actual rho between one tenth of the bound and the bound | held (14 of 14) |

Recorded failures: the first side-8 floating-point run stopped at its starting point; the side-9 run with all offsets did not finish in 590 s; the first side-16 run was stopped by its 500 s limit before printing weights and was repeated with a longer limit; the first two rational roundings at side 7 were invalid (far value -1.1e-3 at (2,0,0,0)) and were repaired by changing one atom from 4/9 to 3/7.

## Not done / not checked

- **GAP:** no gate and no split angle is proved for the Wilson, induced or native law. Input (P) is untouched.
- No second reader and no second model family for any statement here.
- The class of Section 1 is Gram-level. Criteria with products of three or more projections, other block shapes or index arrangements, or non-variance methods are not excluded by Theorem 3.1.
- Between 750 and 863 blocks the obstruction is only computed, not proved.
- g_6 for the massive Gaussian at m l = 4 to 8 is not computed. The proved pass is at m l = 9.
- Theorem 2.1 (c) uses convergence of lattice Dirichlet Green functions on polyhedral domains, and their convergence under dilation at an edge, without citation. The transfer to the native law rests on asymptotic freedom at the block scale and is conjectured.
- The Maxwell bound is a continuum-limit computation with the lowest mode; lattice corrections and the approach of the pinned compact U(1) law to it are not quantified.

## Questions for the strategist

1. Replace (Q_B) by the side-6 gate g_6 > 0.8661, or by the split condition (7.1), as input (Q) of route R552 / CMV7?
2. NA2 (sign of the first non-abelian correction) is aimed at g_4. No g_4 value certifies anything (Theorem 3.1). Should it be aimed at a split angle of (7.1) instead?

## Resume here

1. **Codex review**, in this order: identity (4.1) and the exact replay of the five certificates with fresh code; Theorem 3.1, families (a) and (b); Theorem 2.1 (a) and (c); the Gaussian split bound of Section 6.
2. A certified computation of g_6 for the lattice Gaussian at m l = 4, 6, 8 and n = 2, 4 (the D2 method with a symmetric-sector or restarted eigensolver), to replace the bound at m l = 9 by a sharp calibration.
3. On the analytic side, aim at one split of (7.1) for the native law: the covariance of bounded functions of the two exclusive pieces of a slab-overlapped box, with pins from the actual collar law.
