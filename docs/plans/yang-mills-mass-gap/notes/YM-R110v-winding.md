# YM-R110v. The ultraviolet lemma for the small twisted torus: only winding terms enter the comparison of boxes

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Packet YM-R110v, branch `ym/YM-R110v-claude-mac-b-winding`, on top of YM-R107p. It treats the missing lemma of YM-R110 and YM-R115 (row 4 of YM-SYN2). It concerns R^2 x (small twisted two-torus) and **not** R^4. No ultraviolet estimate is proved here.

## Result

YM-R110 asks that 2 d_B - d_D be small, where d_X compares the partition function of the box X with its Gaussian value, B = (3l, 6l; l, l), and D is its double. YM-R115 lists the ratio of the normalizations as a separate estimate (E4), and the common bare coupling as another (E1). Neither is separate if the renormalization is local:

1. **Theorem 1.** Let the scalar of a block step be a sum over connected sets of blocks. The sets with fewer blocks than the shortest side cancel in 2 c_B - c_D, because D contains each of them exactly twice as often as B. What is left falls exponentially in the side. So the size of the scalars does not matter, for example of the vacuum energy. What matters is that the constants A and kappa of their local expansion are uniform.
2. **Theorem 3 and Corollary 4.** On the last lattice an ordinary Laplace argument suffices, with errors that are powers of the side. For the Wilson action this makes Theorem 9 of YM-R107 quantitative: there is a constant C such that for all l >= 2 and **beta >= C l^27** the seed holds in both flux sectors, so in each flux sector the gap on Z^2 x (twisted Z_l^2) is at least .68/l. The constant from this proof is absurdly large (about 10^40 at l = 2).
3. **Theorem 6 (reduction).** The lemma of YM-R110 follows from two properties of one construction, on four partition functions (B and D, with one and with both twists): (R1) its scalars are sums of local terms with exponential decay, and (R2) its last density has the usual upper bound and the usual expansion near the flat connections.
4. **What is left** is therefore a theorem of the kind that the November source proves for periodic cubes, on rectangles and with the signs of the twist, plus the locality (R1) of its scalars. **The source does not give (R1)**: `claude-mac-a` read it for this question (YM-R110w, branch `ym/YM-R110w-claude-mac-a-scalar-reading`, c6ad8240) and answers no as a whole. The couplings on the two boxes are tuned separately, one determinant has only bounds, and one part of the scalar may depend on the torus. The successor packet YM-R110x takes a route that needs neither (R1) nor rectangles.

The step that fails for U(1) is Lemma 2: with a center twist the flat connections of SU(2) are isolated up to gauge transformations. For U(1) the twist is not flat, and the photon has zero modes.

## Labels

- Theorems 1, 3 and 6, Lemmas 2 and 5, Corollary 4: **conjectured** (complete paper proofs). Two hosted models read them in two rounds (`ledger/evidence/YM-R110v/`), no person has. Both accept Theorems 1 and 3, Lemmas 2 and 5 and Corollary 4, and the algebra of Theorem 6. After their second round the term C_0 |y|^2 was added to (A2), and two lines of the proof of Theorem 3 were adapted to it. No referee has seen that change. It is not used for Corollary 4 (there R = 0). Both object that the hypotheses of Theorem 6 are not established, which is what this note says. Corollary 4 uses Theorem 8 and Proposition 4 of YM-R107.
- That finite-size corrections of a convergent polymer expansion are exponentially small is classical (from memory, unverified). New is only its use for this lemma.
- Statements about the November source: as read in YM-R110 and YM-R110w, and by me at the same pin for the remarks after Theorem 6. Source-claims.
- Numbers in Lemma 5 and the tests: double precision.

## Evidence

**Setting.** SU(2) as unit quaternions with the norm of R^4. X is a torus with sides L_1, L_2, L_3, L_4 >= 2, V sites, Lam = max L_i. The signs eps are -1 on one stack of plaquettes of the plane (3,4) (class a), and in addition on one stack of the plane (1,2) (class b). The stacks sit at the last coordinates (L_i - 1, L_j - 1). S_z(U) = sum_p (1 - eps_p a_0(U_p)) = delta^2/2 with delta^2 = sum_p |1 - eps_p U_p|^2. With r_X = Z_b(X)/Z_a(X) the cost in the sector e, with tau = (-1)^e, is

kappa^(e) = 2 log Z_a(B) - log Z_a(D) - log 2 + log[(1 + tau r_B)^2/(1 + tau r_D)].   (1)

### 1. Scalars

A *polymer* is a finite connected set Y of sites (nearest neighbors), |Y| its number of sites. Let n be the shortest side of the torus X. Suppose the numbers phi_X(Y) satisfy, with constants A and kappa > 0 and a translation-invariant function phi of the finite connected subsets of Z^4,

- (H1) for each x: the sum over Y containing x with |Y| < n of |phi_X(Y) - phi(Y^)| is at most A e^(-kappa n), where Y^ is the lift of Y to Z^4;
- (H2) for each x: the sum over Y containing x of |phi_X(Y)| e^(kappa |Y|) is at most A.

**Theorem 1.** Let c_X = sum_Y phi_X(Y). If D is a double of B and both have shortest side n, then |2 c_B - c_D| <= 4 A |D| e^(-kappa n). For two classes of signs on the same torus with the same phi, |c_X^a - c_X^b| <= 4 A |X| e^(-kappa n).

*Proof.* Let |Y| < n. Lift a spanning tree of Y. If two neighbors in Y had lifts that are not neighbors, then the tree path between them and the edge would be a closed walk that winds, with at most |Y| < n steps, which is impossible. So Y has a connected lift with the same number of sites, unique up to periods. Conversely a connected set of fewer than n sites in Z^4 has diameter at most n - 2 and projects one to one, without new neighbors. Hence polymers through x with |Y| < n correspond to the connected sets of the same size through a lift of x. Write c_X = sum_x sum_(Y through x) phi_X(Y)/|Y|, and let f be the sum over connected sets through 0 in Z^4 with fewer than n sites of phi(Y^)/|Y^|. It is the same number for B and D. By (H1) and (H2), |c_X - |X| f| <= 2 A |X| e^(-kappa n). Since |D| = 2|B|, f cancels, and 2|B| + |D| = 2|D|. The second claim is the same with one torus. QED

**All levels together.** Let l = L^k M with L >= 2. At level j the box D has 36 n_j^4 sites with n_j = L^(k-j) M. If (H1) and (H2) hold for each j < k with the same A and kappa, and kappa L M >= 8, the scalars of all levels contribute at most

eps_1 = 150 A (L M)^4 e^(-kappa L M),

because the terms with n = L^i M fall by a factor of at least 180 from one i to the next. With A = kappa = 1 this is below .01 for L M >= 22. The number of levels does not matter.

*Example* (`kg_all.txt`). For one Gaussian step with mass one, c_X = -(1/2) log det is of the order of the volume, but 2 c_B - c_D is 2.1e-5 at n = 4 and 8.7e-10 at n = 8.

### 2. Almost flat is near flat

*Tree gauge.* Let T be the comb tree: links (x, mu) with x_mu <= L_mu - 2 and x_nu = 0 for nu > mu. Every configuration has a gauge transform with U = 1 on T. Omega_mu is then the link in direction mu at x_mu = L_mu - 1 and all other coordinates 0. Turn the configuration by a global gauge transformation so that omega_3 (the vector part of Omega_3) is a nonnegative multiple of e_1, and omega_4 lies in the span of e_1 and e_2 with nonnegative second component. The reference connections Gam (four, with signs s_1, s_2) are 1 on links with x_mu <= L_mu - 2, and s_1, s_2, e_1, e_2 on the links with x_mu = L_mu - 1 in the directions 1, 2, 3, 4. They are flat for class a. Let D(U) be the minimum over the four of max_l |U_l - Gam_l|; it is at most 2.

**Lemma 2.** Class a: S_a(U) >= D(U)^2/(32 Lam^2). Class b: S_b(U) >= 1/(8 Lam^2).

*Proof.* If a closed path is contracted across the plaquettes p_1, ..., p_N, its holonomy differs from the product of their signs by at most sum_i |1 - eps_(p_i) U_(p_i)|, which is at most sqrt(N) delta if the p_i are distinct. In the tree gauge U_l is the holonomy of the path: tree, l, tree. (i) For x_mu <= L_mu - 2 contract by moving l across the steps in the directions nu > mu: N <= 3 Lam, so |U_l - 1| <= 1.23 Lam delta. (ii) For x_mu = L_mu - 1 do the same, and then slide the closed line in direction mu across the steps in the directions nu < mu. This ends at the loop of Omega_mu, with N <= 3 Lam + 3 Lam^2 distinct plaquettes, so |U_l - Omega_mu| <= 2.13 Lam delta. The stacks are not met, because the plaquettes used have a coordinate at most L_nu - 2. (iii) The commutator of Omega_mu and Omega_nu differs from its sign z by at most Lam delta =: eta.

Let eta <= 1/2. For quaternions a_0 of the commutator is 1 - 2|omega_mu x omega_nu|^2. For the plane (3,4), z = -1, so 4(1 - |omega_3 x omega_4|^2) <= eta^2. Therefore |omega_3|, |omega_4| and the sine of their angle are at least sqrt(1 - eta^2/4) >= .968, and |Omega_3 - e_1|, |Omega_4 - e_2| <= .51 eta. For mu = 1, 2 and nu = 3, 4, z = 1, so |omega_mu x omega_nu| <= eta/2. This gives |omega_mu x e_1| <= .52 eta and |omega_mu x e_2| <= .67 eta. The sum of the squares is at least |omega_mu|^2, so |omega_mu| <= .85 eta and |Omega_mu - s_mu| <= .87 eta with a sign s_mu. In class b, z = -1 also for the plane (1,2), so |omega_1 x omega_2| >= .968. But |omega_1||omega_2| <= .19: a contradiction. So eta > 1/2 always in class b, and S_b = delta^2/2 >= 1/(8 Lam^2). In class a, D(U) <= (2.13 + .87) eta = 3 Lam delta if eta <= 1/2, so S_a >= D^2/(18 Lam^2). If eta > 1/2, then S_a > 1/(8 Lam^2) >= D^2/(32 Lam^2) because D <= 2. QED

*Test* (`lemma2.py`, 4,200 configurations of four kinds on seven boxes): the largest D/(Lam delta) is .21, where the proof gives 3. In class b cooling ends at actions of 6.7 to 9.3, near pi^2, where the lemma gives .001 to .03.

### 3. The last lattice

Let rho_z be nonnegative gauge-invariant densities on the configurations of X, and t >= 3, v >= 0, c_0 > 0, C_0 constants such that

- (A1) rho_z <= exp(v - c_0 t S_z) everywhere;
- (A2) for class a, where D(U) <= 1: rho_a = exp(-t S + R) with |R| <= v + C_0 |y|^2, S >= c_0 S_a, and in the coordinates U_l = (sqrt(1-|y_l|^2), y_l) Gam_l one has |S - H(y)/2| <= C_0 |y|_max |y|^2 and H(y)/2 <= C_0 |y|^2, with a quadratic form H, the same for the four Gam. (|y|_max is the largest component. The term C_0 |y|^2 in R allows corrections to the quadratic form of relative order 1/t, as one-loop terms are. The common H for the four Gam is natural: a center transformation in direction 1 or 2 maps one Gam to another, and it is a symmetry of the action and of every step built from closed paths that do not wind.)

Let G_X(t) be the leading Laplace term of the integral of exp(-t S) over the four orbits. It is a constant that depends only on X, times t^(-9V/2) (det H)^(-1/2), with the determinant in the coordinates w below.

**Theorem 3.** There is C_* that depends only on c_0 and C_0 such that, if E = C_* V^(5/2) Lam^3 (log t/t)^(1/2) <= 1, then |log int rho_a - log G_X(t)| <= v + E and int rho_b / int rho_a <= e^(2v)/t.

*Proof.* C denotes constants that depend only on c_0, C_0.

*Coordinates.* In the tree gauge 3V + 1 links remain. Write Omega_3 = (sin a, cos a e_1) and Omega_4 = (sin b, cos b (cos c e_2 + sin c e_1)) after the global rotation, with a, b, c in (-pi/2, pi/2). The Haar measure of the pair is (2/pi^2) cos^2 a cos^2 b cos c da db dc times the rotation, which drops out. With the y_l of the other 3V - 1 links these are 9V coordinates w. Near each Gam the density J of the measure satisfies |log(J/J(0))| <= 2|w|^2 for |w|_max <= 1/2. Since |y_l| <= |U_l - Gam_l| and |a|, |b|, |c| <= 1.12 D, we have |w|_max <= 1.12 D. So Lemma 2 gives S_a >= |w|_max^2/(41 Lam^2), and S >= lam |w|^2 with lam = c_0/(369 V Lam^2) where D(U) <= 1. The passage from y to w changes two links, is linear and isometric to first order, and keeps (A2) with C in place of C_0. By scaling, H(w)/2 >= lam |w|^2.

*Far region.* Let r <= 1/2. Where |w|_max >= r or w is not defined, S_a >= r^2/(41 Lam^2), so the integral over this set is at most exp(v - c_0 t r^2/(41 Lam^2)). On the other hand H <= C gives G_X(t) >= e^(-C V) t^(-9V/2). With r^2 = C V Lam^2 log t/t the far region contributes at most e^v t^(-V) G_X(t).

*Near region.* It lies where D(U) <= 1, because r <= 1/2, so (A2) applies. For |w|_max <= r, |t S - log(J/J(0)) - t H/2| + C|w|^2 <= (C t r + C)|w|^2 <= eps t H/2 with eps = (C r + C/t)/lam <= C V^(3/2) Lam^3 (log t/t)^(1/2). The second term on the left is the quadratic part of R. So the integral lies between e^(-v) (1+eps)^(-9V/2) (1 - P) G_X(t) and e^v (1-eps)^(-9V/2) G_X(t). Here P occurs only in the lower bound. It is the probability that the Gaussian vector with weight exp(-(1+eps) t H/2), whose covariance is at most 1/(2 lam t), has a component above r. It is at most 18 V exp(-lam t r^2) <= 18 V t^(-2) for a suitable constant in r^2. The logarithms are at most v + 9 V eps + 36 V t^(-2) + 2 t^(-V), which is at most v + E.

*Class b.* int rho_b <= exp(v - c_0 t/(8 Lam^2)) by Lemma 2, and int rho_a >= e^(-v-1) e^(-C V) t^(-9V/2). If E <= 1 with C_* large, then t/log t >= C V Lam^2, and the ratio is at most e^(2v)/t. QED

**Corollary 4.** There is an absolute constant C such that for l >= 2 and beta >= C l^27 the Wilson theory satisfies |kappa^(e) - kappa_G(3l; 6l, l, l)| <= .01 on B = (3l, 6l; l, l) for both e. Hence kappa^(e) <= .0295 < 1/19, and by Proposition 4 of YM-R107 the transfer matrix in each flux sector has a gap of at least log(95/12)/(3l) on all circles of length 3l 2^i, i >= 1.

*Proof.* Theorem 3 with rho_z = exp(-beta S_z), t = beta, v = 0, c_0 = 1, on B and D: V <= 36 l^4, Lam = 6l, so E <= C l^13 (log beta/beta)^(1/2). The powers of t cancel in 2 log G_B - log G_D - log 2, which is therefore the limit of kappa^(e) for beta to infinity, that is kappa_G by Theorem 8 of YM-R107. Now use (1) and Lemma 5. QED

**Lemma 5.** kappa_G(3l; 6l, l, l) <= .0195 for all l >= 2, and <= .0056 for l >= 4.

*Proof.* By Theorem 8 of YM-R107, kappa_G is a sum of 2 log[(1+q)/(1-q)] (two polarizations) over the momenta p = x/l with x = (pi k/3, pi m_3, pi m_4), modulo 2 pi l, where **m_3 and m_4 are not both even**. The three classes of (m_3, m_4) are the three colors. Momenta with both even, such as p = (2 pi/(6 l), 0, 0), would each cost far more than 1/19, and the twist removes them. Here q = exp(-3 l omega(x/l)) and cosh omega(p) = 1 + sum_j (1 - cos p_j). For fixed x the product l omega(x/l) does not decrease with l as long as |p_j| <= pi. Indeed this is equivalent to sum_j p_j sin p_j <= omega sinh omega. It holds because p sin p <= 2(1 - cos p) (that is, tan y >= y) and omega sinh omega >= 2(cosh omega - 1) (that is, y >= tanh y). So for l >= 4 the modes with all |x_j| < 4 pi contribute at most their value at l = 4. For the others |p_j| <= pi gives omega >= .484 |p|, and they add at most 3e-6. The values at l = 2, 3, 4 are .01942, .00799, .00559 (`kg_all.txt`). QED

### 4. The reduction

**Theorem 6.** Let l = L^k M and one bare coupling beta. Suppose that for X = B, D and both classes z

- (R1) Z_z(X) = exp(sum_(j<k) c_j^z(X)) int rho_X^z, where c_j^z(X) is a scalar as in Theorem 1 on the torus X/L^j, with A and kappa independent of j, l, X, z, and with a function phi_j that does not depend on X and z. (That one phi_j can serve both classes: move the signs into the boundary conditions. Then all four partition functions belong to one theory on Z^4, with fields that are periodic up to constant gauge transformations Om_mu, where Om_3 Om_4 = -Om_4 Om_3. A gauge covariant step that is local cannot see the Om_mu on a set that does not wind.);
- (R2) rho_X^z satisfies (A1) and (A2) on the torus with M in place of l, with common t, c_0, C_0, v and a common form S;
- (R3) the number k_* = 2 log G_B(t) - log G_D(t) - log 2 formed with S differs from kappa_G(3l; 6l, l, l) by at most u.

If kappa L M >= 8, E <= 1 and q = e^(eps_1 + 2v)/t <= 1/2, then for both sectors

|kappa^(e) - kappa_G(3l; 6l, l, l)| <= eps_1 + u + 3(v + E) + 6 q.

So the seed holds at this mesh if the right side is below .033, or below .046 for l >= 4.

*Proof.* Insert (R1) in (1). The scalars enter as 2 C^a(B) - C^a(D), at most eps_1 by Theorem 1. Theorem 3 on the last lattice replaces the integrals by G_B and G_D with errors 2(v+E) and v+E. r_X <= q by both theorems, and the last term of (1) is at most 6q. QED

*What the November source has in place of (R2)* (read at the pin). The density is exp(v V - action - E) times a gas (`YM/RG/History.lean:167-170`). Where every plaquette is within the threshold t_0 of 1, the gas is 1 (`YM/RG/Activities.lean:135`) and the quadratic part of the action is as in (A2). Where a plaquette exceeds t_0 the action grows only linearly (`YM/RG/PathActions.lean:205`), so (A1) is false as written. In its place the gas is at most 2 V exp(-m^(1/5)) there, by `KBound` (`YM/RG/Activities.lean:102`), with m = exp((log log beta)^2). In the proof of Theorem 3, (A1) is used only for the far region and for class b. Both uses survive as long as V log t is small against m^(1/5). YM-R110x carries this out.

*Remarks.* (a) (R3) needs no estimate if S does not depend on beta and the representation also holds at fixed l for beta to infinity, with v to 0: then the limit of kappa^(e) is kappa_G on one side and k_* + O(eps_1) on the other, so u <= eps_1. (b) M may be a fixed number. It may also grow like a power of log t, as the size condition of the source requires (side at least 100((log beta)^2 + 1), YM-R110): E still tends to 0, since it is a power of M times (log t/t)^(1/2). (c) Bounds per site on the remainder, as in YM-R110, item 2, give v = 36 M^4 times the bound per site. The quoted ones (beta^(-11/10) and exp(-m^(1/5)) with m = exp((log log beta)^2)) are small enough. (d) The effective coupling at a level may depend on the box only through winding terms. This is what (H1) allows, and it replaces the item E1 of YM-R115. (e) Theorem 1 does not use the twist. For R^4 it also removes the scalars, but there the last integral has a coupling of order one, and Theorem 3 says nothing.

**How YM-R115 changes.** E1 and E4 are contained in (R1). E2 and E3 become (A1) and (A2), on a last lattice whose side may be a fixed number. The budget is measured from kappa_G on the fine mesh (at most .0056 for l >= 4), not from the coarse value .0194.

## Not done / not checked

- (R1) and (R2) are not proved for any construction. For the November source (R1) fails as a whole (YM-R110w). YM-R110 reports a comparison of periods for a mixed second derivative (its item 5) and a prediction for the couplings that does not depend on the period (its item 3).
- The existence of a continuum limit on R^2 x T^2 is a separate question. The seed gives a gap that is uniform in the mesh.
- The constants in Theorem 3 were not optimized. The power 27 is an artifact of the proof.
- Lemma 2 was tested with random configurations, not with a search for the worst case.
- No search of the literature was made.

## Questions

1. To a reader of the source: is the scalar v of one step defined as a sum of activities at zero field, and is the activity of a set that does not wind the same function on every torus? If yes, (R1) follows from the bounds that are already there. *Answered by YM-R110w: no as a whole.*
2. To the PI: is the plan "rectangles and signs in the November construction, then Theorem 6" acceptable as the definition of row 4 (c)?
3. Does the November construction treat all blocks by local rules, or does it use the symmetry of the cube (YM-R110: signed permutations) in an essential way? *My reading: the rules are local, but every torus is a cube (`YM/Lattice/Site.lean:17`), and the average over signed permutations is part of the definition of the action (`YM/RG/PathActions.lean:228`). YM-R110x keeps the cubes.*
