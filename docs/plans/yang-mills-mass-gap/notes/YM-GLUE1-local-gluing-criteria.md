# YM-GLUE1. Gluing finite certificates across shared links: a block criterion, and why thin regions cannot satisfy one at beta = 2.3898

> **Review notice, December 22, 2026.** Reviews YM-GLUE1r (`486c43423`) and YM-GLUE1s (`6792df003`), both within the author's model family: accepted, no error found. Four corrections of the text below are part of the accepted statement.
> (1) The positivity step of section 5 is written out in YM-GLUE1s, section 2. (2) The bound "B < 1.8 l_1" is false in some cells and is replaced there by a condition checked in every cell. (3) Theorem 3 holds for every even L >= 6, and its scalar inputs, with J(2.3898) < 1/4, are certified by
> integer interval arithmetic. (4) Corollary 4 (b) is to be read as in YM-GLUE1s, section 6.
> **Correction, same day, found by Codex.** Theorem 2 (i) was stated for all sides growing in any way. It needs sides of comparable length, and the text below now says so. The two reviews had missed this.
> **Reading by another model family (Codex), December 22, 2026:** accepted with changes. They are made below: the domain of Theorem 2, the transport cost and the distance in Theorem 1', the cutoff limit in Lemma 1, the meaning of the order in Lemma 2, and the scope of Corollary 4. The interval program of YM-GLUE1s was read, not run again. A second reading by the same family (December 23) accepts the changed text, with further precisions that are made below. The main one: a transfer gap that is uniform in the volume does not by itself exclude order on finite rings. Corollary 4 (c) now says what is excluded.

Author: `claude-opus56-glue` (Claude Opus 5.6), December 22, 2026. Packet YM-GLUE1, branch `ym/YM-GLUE1-claude-opus56-glue` from master 087cfdb1a.
SU(2) Wilson action, weight exp(beta sum_p (1/2) tr U_p), beta = beta_t = beta_s = 11949/5000 = 2.3898 unless stated, k = 1/beta.

## Result

**Negative at this coupling for every finite graph used so far** (in part a paper proof, in part with computed order as input; items 2 to 4). A certificate on a finite region D says the same thing about every quotient of Z^4 into which
D embeds. At weak coupling, quotients with one short period have a broken center symmetry and no gap uniform in the volume. Hence no theorem
whose hypotheses hold on these quotients too can derive a bound uniform in the volume from a true finite inequality on such a D. The precise statements are in section 6.

1. **Theorem 1 (sufficient criterion).** For a block V of links, or a finite family of blocks that contains links of every direction, let R_V be the averaged Kantorovich influence, modulo gauge transformations, of one exterior link.
   If R_V < 1, the transfer matrix has a gap at least log(1/R_V)/h on every torus into which V embeds, uniformly in the volume. Theorem 1' gives the bound on
   the pinned K_s, for every pin, at a fixed stride s. Temporal frames are integrated inside the block; lateral pins take every value.
2. **Theorem 2 (diagonal quotient).** On Z^4/<e_i +- e_j> the half-trace of the shortest closed loop has long-range order for every beta >= 2.29 (certified; the numerical threshold is 2.2864), on tori with sides of comparable length. So at
   beta = 2.3898 no certificate on regions that embed there can give a uniform gap through a criterion of the class of section 6, in any metric. This covers the single links of all directions, also together with arbitrary blocks in planes of one
   fixed orientation. It does not cover plaquettes in all six orientations.
3. **Theorem 3 (period two).** At beta = 2.3898, for all large even L, the transfer matrix on the spatial torus 2 x L x L has a gap below (1/2) log 3 = .5493. The open corner and the open cube, in every orientation, and the open two-corner
   graph of F11, in one orientation, embed in period two. So no estimate on these graphs alone implies K_1 <= 1/3 in every volume. This is the bound that the
   row-sum route needs at q = 1/2.
4. **Computed, not proved:** the slabs of period P = 2, 3, 4, 5 are ordered at beta = 2.3898, and P = 6 is not. With this input no criterion of the class of section 6 on a region
   that embeds in period 5 can give clustering that is uniform on finite rings, which is what Theorem 1 gives. A usable region, with the exterior links it conditions on, needs at least six sites in every direction.
5. **Neighbor budget.** In R_c + sum H_cc' <= (1/3)^(1/2) = .57735 the neighbors have the room .57735 - R_c. It is .00539 with F11 and .23072 with the exact constant of
   F12 (e_join < .0978, R_c < .34663). By item 4 any valid neighbor
   bounds that use data on regions embedding in period 5 have a sum of at least 1 - R_c: .428 and .653. The paper proof (Theorem 3) shows only that they exceed the room, and only for data on regions one cell thick.
6. **Finite inequality left:** R_V < 1 for a box of n >= 6 sites per side. A Monte Carlo lower estimate of R_V is 1.33 (flat pins) and 1.39 (Haar pins) at n = 6. If the inequality holds
   for some n, that n is probably 9 or more (23,328 links, 21,384 pinned links). Exact contraction and Bernstein covers do not reach this size. **So part (b) of the goal is not met.**

A tighter one-corner or two-corner certificate does not change items 2 to 4. The seed and the gap remain open, and nothing here concerns the continuum limit.

## Labels

| Statement | Label |
|---|---|
| Theorems 1, 1', 2; Lemmas 1 to 3; Corollary 4 | paper derivation, **accepted with changes** by a reader of another model family; the changes are made and not read again |
| J < 1/4 in Theorem 2 | certified at 2.29 and 2.3898 by integer interval arithmetic, one program (YM-GLUE1s); the value .23640 is double precision |
| Theorem 3 | paper derivation, **accepted** by a reader of another model family, for every even L >= 6; its scalar inequality is certified by one integer interval program (YM-GLUE1s), which was read but not run by that family. It bounds the gap on period two from above and does not prove deconfinement there |
| Order at P = 2, 3, 4, 5 | computed (Monte Carlo); public critical couplings are **source-claims** |
| R_V at n = 2, 3, 4, 6 | computed lower estimates; the extrapolation in n is a guess |
| e_join < .0978 (YM-N41F12, 30ec8bb95) | computed exactly there, one program, unreviewed; used only in the budget of section 7 |
| Statements on the two public sources (section 9) | source-claims, with my reading |

**Earlier work.** Clustering uniform in the spatial field excludes a deconfined phase: Borgs and Seiler 1983, (II.54), and the remark in YM-R109. Their Corollary III.5 and Theorem III.7
prove deconfinement for one and several time layers by infrared bounds (YM-R123). Proposition 5 of N38jar is the period-one case for frames. Theorem 1 is close to
Proposition 1 of YM-DS1, a Dobrushin-Shlosman condition with frozen links; the additions are the distance modulo gauge, the comparison with the transfer
matrix and the pinned form. Theorem 1' uses the oscillation argument of YM-N40, section 4. I did not search the literature for Theorems 2 and 3 and claim no priority.

## 1. Conventions

Links are unit vectors of R^4; x.y = (1/2) tr(x y^-1). A plaquette weight is exp(beta x.y'), where x is a link and y' the transported opposite link. The kernel K(x,x') = exp(beta x.x') on S^3
is strictly positive, with eigenvalues proportional to I_(j+1)(beta). rho is the geodesic or the chordal distance on SU(2).

For a finite set V of links of Z^4, dV is the set of links outside V that share a plaquette with a link of V. Let Lambda = Z^4/Gamma be a finite quotient. **V embeds in Lambda** if

(E)  V -> Lambda is injective, and the images of V and dV are disjoint.

Under (E) the conditional law of V in Lambda, given all other links, is the one in Z^4 at the lifted pins. Each plaquette at e in V has one lift through e. If it contains a second
link e' of V, its lift contains a translate of e' by some gamma in Gamma. That translate is in V or in dV; (E) excludes dV and gives gamma = 0. Two links of dV may have one image: their pins are then equal, which is a special case of "every pin".

## 2. Theorem 1: a block criterion modulo gauge

G_V is the group of gauge transformations supported on the sites all of whose links are in V. For l in dV let W_V(l) be the supremum, over pins z, z' that differ only at l, of

    rho(z_l,z'_l)^(-1)  inf over couplings  E  inf_(g in G_V)  sum_(e in V) rho(U_e, (gU')_e).

Let N_mu be the number of links of V in direction mu, and

    R_V = max_mu  N_mu^(-1) sum_(l in dV, direction mu) W_V(l).

If some N_mu is zero, V stands for a finite family of blocks in which every direction occurs, for instance the images of one block under the lattice symmetries. Then N_mu and the sum over dV are summed over the
family, and "V embeds" means that every member does. The boxes of section 8 need no family. Let h be the largest time separation between the midpoints of a link of V and a link of dV.

**Theorem 1.** Let R_V < 1. On every torus into which V embeds, with periods along the time axis and any spatial period lattice, the transfer matrix on gauge-invariant
functions has a gap at least log(1/R_V)/h.

*Proof.* Fix 0 < a < log(1/R_V)/h and the weights w_e = exp(a |t(e)|), with |t| the distance to slice 0 on the time circle. Put d(U,U') = inf_g sum_e w_e rho(U_e,(gU')_e) over all gauge
transformations. This is a pseudometric. Let P be the average over all translates tau V, and over the members of the family, of the conditional resamplings P_tau of tau V; the number of members
only changes the normalization below.

*Contraction.* Given U, U', choose the best g and replace U' by gU'; this changes P_tau(U',.) by the transformation g only. Pass from U to gU' one link at a time. If one link l
changes by r, the distance after P_tau is at most 0 if l is in tau V; w_l r (1 + exp(ah) W(l)) if l is in d(tau V); and w_l r otherwise. The group G_V acts trivially outside V, so the coupling
in W is admissible for d. If several links of dV have the image l, telescoping adds their influences. In the average over the |Lambda| translations, l in direction mu lies in tau V for N_mu of them, and the boundary terms add to
at most exp(ah) R_V N_mu. Therefore the Kantorovich distance W_d satisfies

    W_d(nu P, nu' P) <= (1 - kappa/|Lambda|) W_d(nu,nu'),   kappa = min_mu N_mu (1 - exp(ah) R_V) > 0.

*Comparison.* Let G >= 0 be a function of slice 0 with mean one under the Wilson law m. The law Gm is invariant under every P_tau whose block has no link in slice 0. At most |S_0||V|
translates meet the set S_0 of links of slice 0, and each costs at most |V| exp(a h_V) diam(rho), h_V the time extent of V. Since m P = m,

    (kappa/|Lambda|) W_d(Gm,m) <= W_d(Gm,GmP) <= |Lambda|^(-1) |S_0| |V|^2 exp(a h_V) diam(rho).

So W_d(Gm,m) <= D with D independent of the time period. For a gauge-invariant Lipschitz F on slice t this gives |E(G F_t) - E(F)| <= D Lip(F) exp(-at). Let the time period tend to infinity. For
real gauge-invariant Lipschitz f, with G the shifted and normalized f, the connected part of <f T^t f> is at most C(f) exp(-at). The transfer matrix T is positive and such f times the vacuum are
dense, so the spectral theorem places the spectrum of T/lambda_0 outside the vacuum in [0, exp(-a)]. Let a tend to log(1/R_V)/h. QED

The constant D depends on the volume; the rate does not. No eigenvalue ratio is inferred from bounds on matrix entries.

**Theorem 1' (pinned operators).** Let 0 < t-s < t < P. Let S be a set of whole time slices whose links are frozen, and use blocks tau V minus S. Suppose that for every S made of one or two slices
and every free or frozen link l of direction mu the influences of l on the truncated blocks add to at most R N_mu, with R < 1 and h as above. Let 0 < a < log(1/R)/h. Then for the law pinned at b = X_0,
every b and every position of the slices,

    ||K_s|| <= (B exp(-as))^2 on centered functions,   B = max_mu N_mu R exp(ah) / kappa,   kappa = min_mu N_mu (1 - exp(ah) R),

so K_s contracts uniformly in the volume for every fixed s > log(B)/a.

Conventions for this theorem. The transport cost counts free links only, and gauge transformations are the identity at the sites of the frozen slices. A block that a frozen slice cuts into parts counts as separate blocks, since the parts are conditionally independent; R and h refer to the parts, with distances measured in the open interval of the proof. Each part is updated whenever its translate is, so every free link in direction mu is still updated by N_mu of the |Lambda| translates.

*Proof.* Freeze slices 0 and t-s and change one link l of slice t-s by r. Cut the time circle at slice 0, and let dist be the distance in the open interval that remains. (The distance on the circle would give the bound only for s <= P/2.) No influence crosses slice 0, because its links are frozen at the same values in both laws. Use weights exp(a dist(.,t-s)). Only the resamplings with l in the boundary of the block see the change, and
together they cost at most N_mu R exp(ah) r/|Lambda|. The contraction step gives W_d <= B r between the two laws, so the laws of slice t differ by at most B exp(-as) r modulo gauge. The temporal links are integrated, so
the kernel of L_s is gauge invariant in each unpinned slice. Hence L_s multiplies the Lipschitz constant modulo gauge by at most B exp(-as). The same holds in the
reverse direction, for L_s*. The operator K_s = L_s* L_s is compact with a smooth kernel, so its eigenfunctions are Lipschitz, and an eigenvalue on a nonconstant
eigenfunction is at most (B exp(-as))^2. QED

**Lateral links.** The influence W_V conditions on every exterior link, lateral ones included, and takes the supremum over them. YM-GLUE2 (90783f602) proves that such a supremum fails in the discrete
metric for the single link, the corner, the two-corner block and small cubes (up to four sites per side on Z^4). Theorem 1 does **not** escape this for small blocks. The metric here is different (distance per unit change of the pin), so the counts of YM-GLUE2 do not transfer literally,
but Theorem 2 excludes single links, and the computed order excludes plaquettes, corners, the two-corner block and boxes up to four sites, in every metric. The only blocks left are boxes of at least five sites, where the
boundary count falls like 1/n; the count of YM-GLUE2 also stops deciding there (.860 at n = 5). The other way out is to pay for bad pins by their probability (R552rare, Theorem 4.1), which Theorem 1 does not do.

## 3. Infrared bounds

Let phi_b, phi'_b be the loop variables at the ends of a bond b, coupled across a reflection plane by K_b = exp(beta x.x') (one factor) or
exp(beta x.x' + beta y.y') (two factors), with phi a polynomial of degree one in each factor. Put Psi_b = (K phi K^(-1) phi K)/K.

**Lemma 1 (Gaussian domination).** Suppose that for every bond b there is a reflection of the torus, fixing two hyperplanes, for which the Wilson weight is a superposition over the shared variables s of
F(x,s) F(x',s) times positive definite crossing kernels that contain K_b, and that these reflections permute the bonds. Let c_i >= E(Psi_b - phi_b phi'_b) for bonds in direction i. Then for p != 0, with E_i = 2(1 - cos p_i),

    g(p) = E |phi^(p)|^2 <= ( sum_i E_i/c_i )^(-1),        phi^(p) = (volume)^(-1/2) sum_x phi_x exp(ipx).

*Proof.* Let X = K^(-1/2) phi K^(1/2) and let A = P_N (X - X^T) P_N, with P_N the projection on finitely many eigenspaces of K. A is a real skew matrix. Replace each K_b by K_b^(1/2) exp(h_b A) K_b^(1/2) and call
the partition function Z(h). Since exp(hA) is orthogonal, the Cauchy-Schwarz inequality across a reflection gives |Z(h)| <= Z(h+)^(1/2) Z(h-)^(1/2), with h+ and h- the two reflected fields, zero on the crossing bonds. All
fields obtained from h by repeated reflections form a finite set. A maximizer of |Z| in it with the most zero bonds is h = 0: a nonzero bond could be reflected away, and h+ and h- together have more
zero bonds than two copies of h. So Z(h) <= Z(0). Only the first two Taylor coefficients at h = 0 are needed in the limit N to infinity, and their kernels converge absolutely and uniformly, although K^(-1) is unbounded: phi changes the degree of a harmonic by at most one in each factor, the ratio of neighboring eigenvalues grows only linearly in the degree, and the eigenvalues, proportional to I_(n+1)(beta), decay faster than any exponential. The first-order term of K_b^(1/2) exp(hA) K_b^(1/2) has the kernel (phi - phi')K in this limit. The second-order term is -(1/2) K^(1/2) A^T A K^(1/2) with

    K^(1/2) (X - X^T)^T (X - X^T) K^(1/2) = K phi K^(-1) phi K + phi K phi - phi^2 K - K phi^2.

The second variation of Z at h = 0 therefore reads

    E ( sum_b h_b (phi_b - phi'_b) )^2 <= sum_b h_b^2 E( Psi_b - phi_b phi'_b ).

Take h_b = c_b^(-1) times the difference of exp(ipx) over b, real and imaginary parts. QED

**Lemma 2 (upper bound for Psi).** Let phi^ be any polynomial on R^4 (one factor) or R^8 (two factors) equal to phi on the spheres. In the Fock space with reproducing
kernel exp(beta z.z'),

    K phi K^(-1) phi K <= < phi^ K_x , phi^ K_x' >     as positive kernels.

*Proof.* Let Jf = integral f(x) K_x dx, from L^2 of the spheres to the Fock space. Then J*J = K, and J* is the restriction. So J* phi^ J = phi K, and

    K phi K^(-1) phi K = J* phi^* [ J (J*J)^(-1) J* ] phi^ J <= J* phi^* phi^ J,

since the bracket is, by the polar decomposition of J, the orthogonal projection on the closure of the range of J. QED

The order here is that of positive kernels. The bounds on Psi below are meant after multiplication by K_b, in this order, and then for expectations, not pointwise.

By reflection positivity the expectation of O/K_b is nonnegative for every positive O, so Lemma 2 may be used inside E(Psi_b).

- *One factor*, phi = x.e: phi^ = z.e gives Psi <= k + phi phi', so **c = 1/beta**.
- *Two factors*, phi = x.y: phi^ = z.w gives Psi - phi phi' <= 4k^2 + k(x.x' + y.y'), so **c = 4k^2 + 2ku <= 4k^2 + 2k**, u the mean half-trace of the plaquettes in question.

## 4. Theorem 2: the diagonal quotient

Take v = e_1 + e_2, up to a lattice symmetry. In Z^4/<v> put s = x_1 - x_2. Direction 1 raises s by one and direction 2 lowers it by one. The loop with
phi(x) = (1/2) tr U_1(x) U_2(x+e_1) is closed. It lives on the bond (s,s+1).

Finite tori: divide also by (N/2)(e_1 - e_2), L_3 e_3, L_4 e_4, with N, L_3, L_4 even and at least 4. Then s has period N.

*Reflections in s.* (x_1,x_2) -> (x_2+m, x_1-m) maps s to 2m - s. It moves a site by a multiple of (s-m)(e_1 - e_2), so it fixes exactly the hyperplanes s = m and s = m + N/2 pointwise. The links in directions 3, 4 in these planes are shared. All plaquettes lie on one
side or in the plane, except the 12-plaquettes at the sites x of the plane. Each of them is (1/2) tr(X Y^(-1)), with X = U_1(x)U_2(x+e_1) on one side and its mirror image Y = U_2(x)U_1(x+e_2) on the other.
phi is linear in X. This is a one-factor bond: c_s = 1/beta.

*Reflections in x_3 and x_4.* These are the usual ones through midpoints, with the crossing links gauge-fixed to one. The loop couples through its two links: c = 4k^2 + 2k.

**Lemma 3.** E phi^2 >= 1/4 on these tori.

*Proof.* The map (x_1,x_2) -> (-x_2,-x_1) moves x by a multiple of v, so it fixes every site. It maps U_1(x) to the inverse of U_2(x-e_2) = U_2(x+e_1). The parity of x_1+x_2 is well defined, and
the links in directions 1, 2 that start at even sites are exchanged with those that start at odd sites. The links in directions 3, 4 are shared. A 12-plaquette is (1/2) tr(O theta(O)^(-1)) with O = U_2(x)^(-1)U_1(x).
The other plaquettes lie on one side or in the shared part. So the law is reflection positive. The loop is W = U_1(x) theta(U_1(x))^(-1), and
chi_1(W) = sum_mn D_mn(U_1) conj(D_mn(theta U_1)) has nonnegative expectation. Since phi^2 = (1 + chi_1(W))/4, the claim follows. QED

Let J(beta) be the integral over the Brillouin zone, with the normalized measure, of 1/(beta E_s + (E_3+E_4)/(4k^2+2k)). It decreases in beta.

**Theorem 2.** Let J(beta) < 1/4. This is certified for beta >= 2.29 (YM-GLUE1s; the root of J = 1/4 is near 2.2864 in double precision), and J(2.3898) = .23640.
(i) On the finite tori, liminf E (volume^(-1) sum phi)^2 >= 1/4 - J(beta) > 0 as N, L_3, L_4 grow with bounded ratios, while E phi = 0.
(ii) Let direction 4 be time and let A be the number of sites of the spatial torus. Let J_A be J with the integral over the spatial momenta replaced by the normalized sum over those of the finite torus, without p = 0. Once J_A < 1/4, the gap theta_A satisfies tanh(theta_A/2) <= c/(4A(1/4 - J_A)), c = 4k^2+2k. This holds for large sides, since J_A -> J(beta) as the two spatial sides grow with bounded ratio. So theta_A = O(1/A).

*Proof.* (i) follows from Lemma 1, Lemma 3 and the sum rule E phi^2 = volume^(-1) sum_p g(p), since the sum of the bound over p != 0, divided by the volume, tends to J(beta) when the ratios are bounded.
The ratios matter: the modes p = (0,0,p_4) alone contribute about c L_4/(12 N L_3), c = 4k^2+2k. At beta = 2.3898 the whole sum is .2349 for sides 128, 128, 128 but .742 for sides 48, 48, 9216. At fixed N and L_3 the mean square of the average tends to zero as L_4 grows, by the gap of the finite transfer matrix. The mean of phi vanishes because U_1 -> -U_1 is a symmetry. For (ii) let the time period tend to infinity. For spatial momentum p,
g(p_4,p) is the integral over the spectral measure rho_p of sinh(theta)/(cosh(theta) - cos p_4). At p = 0, p_4 = pi, Lemma 1 gives

    integral tanh(theta/2) d rho_0 <= c/4.

The vacuum does not contribute, because phi is odd under the center and the vacuum is even. The sum rule at equal times gives rho_0(total) >= A(1/4 - J_A). QED

**Which blocks embed.** Take v = e_3 + e_4. (E) holds for every V contained in the plane x_3 = x_4 = 0: the links of V + kv sit at (k,k), and the links of dV at (0,0), (+-1,0), (0,+-1) or on the bonds between them. (E) also holds for a single link of any direction: a link of
direction 3 at the origin moves to e_3+e_4, and the direction-3 links of dV are displaced by one unit vector orthogonal to e_3. So a family made of the four single links, or of blocks in planes of orientation (1,2) with single links for the directions 3 and 4, has R_V >= 1 at beta >= 2.29.
A plaquette of orientation (1,3) does not satisfy (E): its link at e_3 in direction 1 has a neighbor at e_3+e_4 in dV, the image of its link at the origin. No diagonal quotient admits plaquettes of all orientations. They embed in period three.

## 5. Theorem 3: period two

On the torus 2 x L x L x T, with short direction 1, let x_p, y_p be the two links at the site p from layer 0 to layer 1, so that phi = x_p.y_p. For a neighbor p' in
direction i let hats denote transport by the links V in direction i of the two layers, and put

    phi' = x^'.y^',  chi = x.y^',  chi' = x^'.y,  C_1 = x.x^',  C_2 = y.y^',  u_i = E C_1.

**Moments.** Given the links V in directions 2, 3, 4, the fields x and y are independent and equally distributed. Let M = E[x (x) x | V], M' = E[x^' (x) x^' | V], N = E[x (x) x^' | V]. Then

    E[phi^2|V] = |M|^2 >= 1/4,      E[phi phi'|V] = |N|^2 >= (tr N)^2/4,      E[phi' chi|V] = tr(N M'),
    E[chi^2|V] = tr(M M'),          E[chi chi'|V] = tr(N^2).

Write m = E phi^2. By translation invariance and the Cauchy-Schwarz inequality,

    m >= 1/4,  n_i = E phi phi' >= u_i^2/4,  and  E chi^2, E|phi phi'|, E|chi chi'| <= m.

Moreover E phi' chi >= u_i/4, and the same for phi chi, phi chi', phi' chi'. To see this split M' = 1/4 + M'_0. The term with M'_0 is Tr(T_1 J T_2 J*), up to a positive factor. Here T_1 and T_2 are the
transfer operators from layer to layer with static charges (spin 1/2 at p and p'; spin 1 at p'), which are positive, and J is a function of one layer. In the same way E C_1 phi' chi >= 0 and E C_1 phi chi' >= 0; E C_2 phi chi >= 0 and E C_2 phi' chi' >= 0.

**Improved constant.** In Lemma 2 take phi^ = sum_a z^_a w^_a, z^_a = z_a(1 + zeta - zeta|z|^2). Then <z^_a K_x, z^_b K_x'> = T_ab exp(beta x.x') on the sphere, with C = x.x' and

    T_ab = A delta_ab + B x'_a x_b - 2 zeta k (x_a x_b + x'_a x'_b) + 4 zeta^2 k^2 x_a x'_b,
    A = k0 + kap C,  k0 = k + 12 zeta^2 k^3,  kap = 4 zeta^2 k^2,     B = b0 + lam C,  b0 = 1 + 16 zeta^2 k^2,  lam = 4 zeta^2 k.

Contract T(x,x^') with T(y,y^'), with A_i, B_i the values at C_i:

    Psi - phi phi' <= 4 A_1 A_2 + A_1((B_2+kap)C_2 - 4 zeta k) + A_2((B_1+kap)C_1 - 4 zeta k) + (B_1B_2 - 1 + 16 zeta^4k^4) phi phi'
                    - 2 zeta k [B_1(chi' phi + phi' chi) + B_2(chi phi + phi' chi')] + kap (B_1+B_2) chi chi'
                    + kap (phi^2 + phi'^2 + chi^2 + chi'^2) - 8 zeta^3 k^3 (phi chi + chi' phi' + phi chi' + chi phi').

With the moment bounds and |C_i| <= 1 this gives E(Psi - phi phi') <= c(zeta;u,m), where

    c(zeta;u,m) = 4(k0^2 + 2 k0 kap u + kap^2) + 2( k0(b0+kap)u + k0 lam + kap(b0+kap+lam) - 4 zeta k(k0 + kap u) )
                + ( (b0+lam)^2 - 1 + 16 zeta^4k^4 + 2 kap(b0+lam) + 4 kap ) m - 2 zeta k b0 u - 8 zeta^3 k^3 u .

At zeta = 0 this is 4k^2 + 2ku. At zeta = .075 it is about 6 percent smaller. Let c_i be its minimum over a grid of zeta at m = 1/4, u = u_i. It increases with u.

**Theorem 3.** At beta = 2.3898 there is L_0 such that for every even L >= L_0 the transfer matrix on the spatial torus 2 x L x L has a gap below (1/2) log 3.

*Proof.* Let theta_0 = (1/2) log 3 and suppose that the gap is at least theta_0 for a sequence of L. By the symmetry of directions 2, 3 there are two parameters, u_s and u_t. Both are in [0, r], r = I_2(6 beta)/I_1(6 beta) = .89736:
given the other links, x has the density exp(beta x.a) with |a| <= 6. Let l_1, l_s, l_t >= 0, w(p) = l_1 + l_s (cos p_2 + cos p_3)/2 and e = (c_t/c_s)(E_2+E_3). Since the spectral measure rho_p of phi is supported on theta >= theta_0,

    l_1 m + l_s n_s + l_t n_t = L^(-2) sum_p integral ( w(p) + l_t exp(-theta) ) d rho_p(theta) <= L^(-2) sum_p min(b_1(p), b_2(p)),
    b_1 = c_t (w + l_t exp(-theta_0))^+ / ( (e+4) tanh(theta_0/2) ),
    b_2 = c_t (2 pi)^(-1) integral (w + l_t cos q)^+ / (e + 2 - 2 cos q) dq.

The bound b_2 is Lemma 1 for each time momentum q. The bound b_1 is Lemma 1 at q = pi, which reads "integral tanh(theta/2) d rho_p <= c_t/(e+4)", with the fact that (w + l_t exp(-theta))^+/tanh(theta/2) decreases in theta. The
minimum is bounded and continuous in p, also at p = 0, so the sum tends to the integral B(l;u_s,u_t). On the other side l_1 m + l_s n_s + l_t n_t >= l_1/4 + l_s u_s^2/4 + l_t u_t^2/4 at m = 1/4. The program `rate` finds, for every
(u_s,u_t) in [0,.8975]^2, weights with

    l_1/4 + l_s u_s^2/4 + l_t u_t^2/4  >  B(l;u_s,u_t).                                                              (1)

The square is divided into 123 cells. In each, the left side at the lower corner exceeds the right side at the upper corner; both sides increase in u_s, u_t. This is a contradiction for large L, uniformly in (u_s,u_t).
For m > 1/4 the left side gains l_1(m - 1/4). The right side is homogeneous of degree one and increasing in (c_s,c_t), so it grows by at most B (dc/dm)/c (m-1/4). Here (dc/dm)/c < .13 at the values of zeta used (.0725 to .0775), and l_1 >= B max_i (dc_i/dm)/c_i is certified in every cell (YM-GLUE1s, section 4). So (1) persists. QED

The least pointwise ratio of the two sides of (1) is 1.0107, at u_s = u_t = .55 (quadratures of 24 and 48 points agree to 3e-5). The method does not exclude the rates .52 and .3466 in this form. With the computed value u = .652
in place of the free parameter, an exploratory evaluation also excludes .3466.

## 6. Locality, and the class of criteria that must fail

**The class.** A *local certificate* is a finite family D of regions of Z^4 (sites, links, plaquettes, with or without pinned exterior links) and a property Q of the Wilson laws on them at the given beta. D contains every region whose data the criterion uses,
up to translation: the rotated copies, and the unions of two rows if an influence between two rows is bounded on their union. A region with pins embeds if (E) holds; an open region embeds if its sites and links have distinct images. D embeds if every member does. A *local-to-global criterion* is a theorem "Q implies
conclusion C on every quotient of Z^4 into which D embeds", where C is a decay rate or a gap that does not depend on the volume. This contains:

- Dobrushin and Dobrushin-Shlosman conditions, in any metric, also modulo gauge;
- row sums as in N40 and in N38jar (3), if R_c and H_cc' are bounded from data on D;
- finite-size gap criteria of Knabe type and the block updates of R552star and R552scan;
- comparisons with a block heat bath, tensorization of variance or entropy with local influences, and disagreement percolation;
- free-boundary finite-volume criteria.

A proof belongs to the class if it never uses that closed loops of a given length are contractible.
A criterion with a further hypothesis that fails on the thin tori, for instance a lower bound on every period, is outside the class and is not excluded.

**Corollary 4.** At beta = 2.3898:
(a) if D embeds in Z^4/<e_i +- e_j>, no such Q is true, for any rate;
(b) if D embeds in period two, no such Q is true for a criterion with K_1 <= 1/3 for all pins, or any gap at least (1/2) log 3, as its conclusion;
(c) if D embeds in period P and the slab of period P is ordered on tori with comparable long sides, no such Q is true for a criterion whose conclusion is clustering of slice functions on finite rings, uniform in the volume in the sense of the proof below. Theorem 1 is of this kind.

*Proof.* A true Q would give the conclusion on the quotients of Theorem 2 or 3. For (b): the pinned law is a Markov chain in t given b. If each one-step operator has norm at most 3^(-1/2) on centered functions, correlations at distance j are at most 3^(-j/2). Let
the period and both arcs tend to infinity. The gap is then at least (1/2) log 3 = .5493. For (c), U_1 -> -U_1 on one layer of links gives E phi = 0. Let f_t be the average of phi over the L^2 transverse sites of slice t. The distance bound D in the proof of Theorem 1 is proportional to the number of links of a slice, hence to L^2, and f_t has a Lipschitz constant of order L^(-2). So Theorem 1 gives
|Cov(f_0,f_t)| <= C exp(-a min(t,T-t)) with C independent of L and T, and the mean square of the average of f_t over the ring is at most C'/T. This contradicts order on tori with T comparable to L. QED

**A gap alone is not enough in (c).** Let K = (1 + J/d)/2 on d = 2^(2n+1) states, J the matrix of ones. Its eigenvalues are 1, simple, and 1/2, so the gap is log 2 for every n. On a ring of length n the trace is 1 + (d-1) 2^(-n), and the constant paths have the weight d 2^(-n) (1+1/d)^n, a fraction that tends to one.
A sign function that is +1 on half of the states and -1 on the others has mean zero, and the mean square of its average over the ring tends to one. (Found by Codex, in this form by Kimi.) So order that is seen on finite rings excludes uniform clustering on these rings. To exclude a uniform transfer gap one needs order after T has gone to infinity at fixed L, as in Theorem 2 (ii).

| Region D | Embeds in | Consequence at 2.3898 |
|---|---|---|
| single links of all directions with all exterior pins, also with blocks in planes of one orientation | diagonal quotient | no gap criterion (paper) |
| open corner, open cube, two faces at a right angle, in every orientation; the F11 graph (12 sites, 17 links, 6 faces) in one orientation; times any number of time steps | period 2 | no criterion for K_1 <= 1/3 (paper); no gap criterion (computed order) |
| the F11 graph in all orientations; unions of two corners that extend over two cells; plaquette, corner or cell with its lateral pins; box of 2 sites per side with pins | period 3 | no gap criterion (computed order) |
| boxes of 3 and 4 sites per side with pins | periods 4 and 5 | no gap criterion (computed order) |

In the rows marked "computed order" the order is numerical, and the conclusion excluded is that of (c).

The F11 graph has the sites 0, e_1, +-e_2, +-e_3, e_1 +- e_2, e_1 +- e_3, e_2+e_3, -e_2-e_3. Its extent in direction 1 is {0,1}, so it embeds in period two in direction 1. Its translates cover all links and all face orientations of Z^3, so one orientation suffices for a covering. A copy whose shared edge has direction 2 has the extent
{-1,0,1} in direction 1 and needs period three. The graph does not embed in a spatial diagonal quotient, since it contains 0 and e_1+e_2, and e_1 and e_2.

**Relation to YM-GLUE2.** The two results were obtained independently (section 10) and exclude different things. YM-GLUE2 uses rare exterior values and the discrete metric; its exclusions concern suprema over lateral links and leave open the row sum (3) of N38jar, which
conditions on no lateral link. Corollary 4 uses the global phase. It holds in every metric, also for averages over pins and also for (3), if R_c and H_cc' are bounded from data on regions that embed. For the natural neighbor influences, two rows shifted by one cell, this is period three and rests on computed order. If H_cc' is taken from the law of the whole
volume, (3) is not a finite certificate and Corollary 4 does not apply. Both results point to blocks thicker than five sites.

**What escapes.** A proof outside the class must use winding, for instance a separate estimate of the Polyakov-loop sector, or a region of at least six sites in every direction. A certificate for one open graph remains true; it cannot be the hypothesis of a volume-uniform theorem.

## 7. Computed order, and the neighbor budget

Slabs P x L^3, m = mean of phi over the slab, Q = E m^4/(E m^2)^2 (Q = 1 for order, 3 for disorder; 1.604 at the Ising critical point, from memory):

| P | public critical coupling | E m^2, largest L | Q at L = 8, 12, 16, 20 |
|---|---|---|---|
| 2 | 1.87348(2) | .4017 | 1.0035, 1.0010, 1.0004 |
| 3 | 2.177 (from memory) | .1820 | 1.028, 1.0070, 1.0029 |
| 4 | 2.2991(2) | .0704 | 1.160, 1.040, 1.018 |
| 5 | 2.3726(45) | .0163 | 1.526(23), 1.387(28), 1.234(34), 1.164(41) |
| 6 | 2.4265(30) | .0012 | 2.06(5), 2.29(8), 2.62(16), 2.47(18) |

The registered decision records order at P = 2, 3, 4, 5. Period 5 is close to critical. Sources: Velytsky, arXiv:0711.0748 (P = 2, 4; P = 2 reproduced in N17b); P = 5, 6 from the table quoted in hep-lat/9501036, read in a search extract only.

**Budget.** N38jar (3) asks R_c + sum_(c') H_cc' <= (q/(1+q))^(1/2) in both time directions. The right side is .57735 at q = 1/2.

| Input | row diameter v(e) = sqrt(e)/(1-e) | room at q = 1/2 | neighbor sum forced by Theorem 3 (data one cell thick) | forced by computed order (data that embed in period 5) |
|---|---:|---:|---:|---:|
| F11, e < .20616 (certified; audited in e8b83b4e8) | .57197 | .00539 | > .00539 | >= .428 |
| F12, e < .0978 (computed exactly in 30ec8bb95, unreviewed) | .34663 | .23072 | > .23072 | >= .653 |

The last two columns concern valid upper bounds for H_cc'. The influence of a row on its neighbor one cell away uses data two cells thick, so for the actual neighbor sum the last column is the relevant one. F12 improves the room by a factor of 43 and also gives K_1 <= .1201 on its own graph, but the forced neighbor sum grows with the room. The sampled values of N38jar (row .130, first-shell sum .277, together .407) are below .577. There is no contradiction: they are lower bounds at selected ancestors
and one shell, and (3) needs the supremum over all ancestors and the indirect propagation. Theorem 1 has no separate row term: the total influence of the boundary on a block, R_V, must be below 1 for some gap, and below 3^(-h/2) for the rate (1/2) log 3.

## 8. The finite inequality that remains

**Inequality (box).** V = all links with both ends in [1,n]^4, so |V| = 4n^3(n-1), |dV| = 24n^2(n-1) + 8n^3, h = n. Quantity R_V of section 2, supremum over all pins in SU(2)^dV. Threshold R_V < 1. It implies a gap at least log(1/R_V)/n on every torus with sides at least n+1.

Lower estimate R_low from the covariances of the links that share a plaquette with the varied link, three seeds (Monte Carlo, not rigorous):

| n | links V | pinned | R_low, flat pins | R_low, Haar pins |
|---|---:|---:|---:|---:|
| 2 | 32 | 160 | 2.17 | 3.27 to 3.74 |
| 3 | 216 | 648 | 1.92 | 2.48 to 2.56 |
| 4 | 768 | 1,664 | 1.69 | 1.96 to 1.98 |
| 6 | 4,320 | 6,048 | 1.33 | 1.38 to 1.39 |

The registration did not predict R_low > 1 for flat pins at n = 6. R_V contains the response of all other links of V and the supremum over pins, so it is larger. The product n R_low still grows at n = 6 (8.0, 8.3); if it levels off near 9, R_low reaches 1 at n of about 9. I have no evidence that R_V < 1 holds for any n: rare bad pins (R552rare, YM-GLUE2) may
prevent it, and then the averaged repair, Theorem 4.1 of R552rare, is needed and not Theorem 1.

**Cost.** Exact contraction of a box with n = 9 has a cut of 3 n^2 (n-1) = 1,944 links; two spins per link already give 2^1944 states before the gauge projection. A Bernstein cover has 3|dV| = 64,152 real parameters. F12 used 128 boxes in six variables. The inequality is **not certifiable by
the methods in use**. Six sites is also the size at which a region of physical size, 1/(T_c a) = 5.3 sites at this coupling (interpolated), first fits.

## 9. Two public sources

Both are unrefereed **source-claims**; I read them for their bearing on this packet only.

- **Minier, Zenodo 10.5281/zenodo.24372848, section III.** He withdraws a gluing estimate for two reasons: a missing dimension factor (n^2 for n in the Hilbert-Schmidt sum), and an eigenvalue ratio inferred from upper bounds on matrix entries. Theorem 1 uses neither: the
  gap comes from decay of correlations at fixed volume and the spectral theorem. In section 3 the dimension enters through the trace of T T'; the term 4k^2 is the full trace over R^4, and the tensor was checked against an independent sum over monomials.
- **Mihajlovic, arXiv:2611.11534v1, Theorem 20.4.** His three-link route is one chain of inequalities, which fails from beta = .3559. My blocks do not use that chain. His Theorem 20.6, which concerns the exact sensitivity of the plaquette block, covers the plaquette blocks of Theorem 1, in his gauge and counting. Here
  the plaquette block in all orientations is excluded at 2.3898 only through the computed order at period three, for a different reason and in every metric. The two ranges are consistent. Neither statement covers boxes of six or more sites.

## 10. Attempts to refute the statements

- **Gaussian field (Theorem 1).** Energy |dA|^2/2 + mu^2|A|^2/2, exact gap 2 cosh m - 2 = mu^2. For n = 1, 2, 3, 4 and mu^2 = .5 to 32 the predicted rate never exceeds m (for example mu^2 = 16, n = 3: R = .388, rate .316, m = 2.887). For Maxwell theory, which has no gap, R = 3, 4.43, 5.51, 5.78 >= 1, as the theorem requires.
  At mu^2 = 8 the single link fails (R = 1.29) and boxes with n >= 3 succeed (.759, .604), so the criterion is not empty for larger blocks.
- **beta = 0.** W_V = 0 and R_V = 0; the transfer matrix is a projection. Consistent.
- **Diagonal quotient (Theorem 2).** Monte Carlo on N = L = 8, 12 at 2.3898: E(mean phi)^2 = .494, above the proved .0136; E_s g = .057 and .031, below 1/beta = .418; E_3 g = .072 and .034, below 1.537. At beta = .5: disorder, E phi^2 = .2502(3), all inequalities hold.
- **Period two (Theorem 3).** At beta = 2.3898, 1.2 and .4 all moment inequalities hold. At .4 and 1.2 the bounds n >= u^2/4 and s >= u/4 are nearly equalities, a sharp test of their constants. At 2.3898: u = .6526(4), m = .476, n = .410, E(Psi_zeta - phi phi') = 1.119 against 1.247 at zeta = 0. The tensor formula agrees with a sum
  over monomials to 1e-14, and a reversed sign is detected at .1. The Cholesky test of positivity of the Gram matrix passes, but it did not detect the reversed sign and is not a discriminating control.
- **Slabs.** g(p) is below the bound of Lemma 1, and E phi^2 >= 1/4 within errors, in all 17 runs.
- **Two errors found while checking.** A first version claimed that Theorem 2 excludes plaquettes and all planar blocks. It overlooked that a block criterion needs links of all directions, and that the rotated planar blocks do not embed (section 4). For a loop of several links the usual insertion exp(h(phi - phi')) has no finite constant for two or more factors. The orthogonal insertion of Lemma 1 repairs it.

Evidence: `ledger/evidence/YM-GLUE1/` (registration, `run.sh`, outputs); programs `Rust/lattice-gauge/examples/ym_glue1.rs` and `ym_glue1_scalar.rs`. Checks S, B and D were registered before their runs. Check G and the first cells of `rate` were seen in trial runs before
the parameters were fixed. The search that led to Theorem 3 and the `moments` runs were exploratory. The last line of `rate` in `output-scalar.txt` does not show the weight ratio 7.25, which a rerun of the final program prints. YM-GLUE2 and YM-N41F12 were read, at the coordinator's request, after all results here had been derived and
the outputs committed (69e3f845e); they changed only section 6 (relation), section 7 (second row) and the paragraph on lateral links.

## Not done

- A second implementation of the interval arithmetic for J and for (1), and of the Gaussian test values G.
- Order at P = 2 without a rate condition, and at P = 3, 4, 5, is not proved at 2.3898. The bound of section 3 gives order for P = 2 only from beta = 3.26.
- R_V itself was not computed for SU(2), only a lower estimate; no search over bad pins.
- Theorem 1' was not tested on a model.

## Resume here

1. **Review first:** Lemma 1 (orthogonal insertion, finite-reflection argument), Lemma 3 (the reflection that fixes every site), and the positivity of E phi' chi in section 5. Theorem 2 depends on the first two only and is the most robust statement, but it covers few regions; the
   exclusion of thicker regions rests on Theorem 3 and on computed order.
2. **Done in YM-GLUE1s** for Theorem 3 (integer intervals). The original task was: replace the double-precision check of (1) by rational or interval arithmetic: 123 cells, a two-dimensional integral with closed-form integrand, margin 1 percent. A better extension phi^ in Lemma 2 would widen the margin; by a hand evaluation the exact level-zero value for two factors is about 13 percent below zeta = 0, against 6 percent reached here.
3. **Do not** spend certificate effort on tighter corner, cube or two-corner constants for the purpose of gluing at this coupling.
4. **Routes left open:** (i) an averaged criterion on a region of six or more sites, with bad pins paid by R552rare Theorem 4.1; it needs statistical, not exact, input at this size. (ii) A criterion with a separate hypothesis on the winding sector, which is outside the class of section 6. (iii) Smaller beta, where the thin slabs are disordered: beta < 1.873 for period two. Theorem 1 with boxes of two or three sites could be tested there.
