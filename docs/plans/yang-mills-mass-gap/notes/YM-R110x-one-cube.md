# YM-R110x. The boxes and the twists as sectors of one theory on one cube

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Packet YM-R110x, branch `ym/YM-R110x-claude-mac-b-group`, on top of YM-R110v. Main subject: SU(2) on Z^2 x (small twisted two-torus). Section 9 concerns R^4.

## Result

YM-R110v reduced the ultraviolet lemma for the small twisted torus to properties of a construction on rectangles, and one of them, (R1), is not in the November source (YM-R110w). This note needs neither rectangles nor (R1). Its main tool also serves the program on R^4: see item 5.

1. **One theory instead of four boxes (Proposition 1).** The source allows any closed matrix group, also a disconnected one. There is a group G with identity component SU(2)^36 and 576 components such that on one periodic cube of side l the sectors of the component field have the weights Z_a(D), Z_a(B)^2 and Z_b(B)^2, up to one common factor. Here B = (3l, 6l; l, l), D is its double, a and b are the two classes of twists, and all three are SU(2) partition functions at the same coupling. In ratios of sector weights the vacuum energy and the running of the coupling cancel exactly.
2. **These three numbers are enough (Lemma 2).** Z_b(D) is not needed for the seed.
3. **Conditional theorem (Theorem 8).** Hypothesis (S), section 8: the periodic construction of the source works for G, with a period that is at most a power of the logarithm of the bar. Then for one large bar and for **every** cutoff, SU(2) lattice gauge theory on Z^2 x (twisted Z_l^2) has in both flux sectors a gap of at least 1.3/l, where l/(number of lattice units per block of the last lattice) stays fixed. So the gap is bounded below in units of the torus, uniformly in the cutoff. A self-contained version for readers outside the program is [YM-R110x-small-torus-theorem.md](YM-R110x-small-torus-theorem.md). [YM-R110t](YM-R110t-continuum-limit.md) derives a continuum limit with the same gap from it.
4. **Status of (S).** The source assumes that the Lie algebra is simple. That of G is not, but G permutes its 36 summands transitively. Section 10 replaces the hypothesis of the source by "no ideal that the whole group preserves", shows that no lemma of the chain asks for a long period, and reports what Lean says about it.
5. **The seed on R^4 does not see the cutoff (Theorem 9).** The two boxes of the seed kappa(t) <= 1/45 (YM-R56) are two sectors of one theory with 16 copies on one cube. The source transports their weights from every fine lattice to the last lattice with an error of at most C P^4 b^96 e^(-b), where P is the period and b the bar. This is step M2 of the strategy note in its lattice form, under the extension of the source to such groups. The obstacle named there (each volume has its own bare coupling) disappears for the two boxes of the seed, because there is only one volume. It comes back between this sequence of lattice theories and a continuum theory (section 9). **What remains on the lattice is step M3, the open problem:** the inequality for the two weights on the last lattice, at a scale where no parameter is small. This note says nothing about it.

In Theorem 8 the step that fails for U(1) is Lemma 2 of YM-R110v, used in Proposition 6: with a center twist the flat connections of SU(2) are isolated up to gauge transformations. For U(1) there are zero modes. Also (S) fails for U(1)^36, because all brackets vanish.

**What this is not.** Theorem 8 is not a statement about R^4, and Theorem 9 proves no gap. The gap of Theorem 8 is not dynamical: the twist gives every gluon a momentum of at least pi/l, and perturbation theory gives the same order. The content is that the bound does not depend on the cutoff. The torus is extremely small in physical units: even with all constants equal to one the proof needs log b above 573, and above 704 with the constants of the constructed histories (section 6 of the self-contained text). There is no statement about a string tension. The existence of a continuum limit is not treated here but in YM-R110t.

## Labels

- Propositions 1, 5 and 6, Lemmas 2, 3, 4 and 7, Theorems 8 and 9: **conjectured** (complete paper proofs, Theorem 8 under (S), Theorem 9 for histories of the group G'). Two hosted models of other families (Gemini 4 Argon and Kimi K3.1 Pro) read sections 1 to 8, and in a second round Proposition 5 in its present form and section 9. Neither found an error that changes the conclusion. Kimi asked for the quantifier over N in (S), for `running` and for the size of c', and corrected a degree in Lemma 7 and two sentences of section 9; all this is done. One number in the first report of Gemini is wrong (it does not enter here), so I do not count its report as an independent computation. `claude-mac-a` (Claude Fable 5.2, same family as the author) derived Proposition 6 independently (YM-R110z), found Lemma 2 on its own and checked Lemma 4 (YM-R110y), and attacked Proposition 5, Lemma 7, Theorem 9 and the Lean statement of (S) (YM-R110xr): no error that changes a statement, one repair in Lemma 7, one limit for the use of Theorem 9 (section 9). The self-contained text was read by the same two hosted models and by `claude-mac-a` (YM-R110xr): no error in a statement. No person has read the proofs.
- Proposition 1 on finite models, the traces and commutators of G: **reproduced** by exact enumeration (`sectors.py`). Lemma 7: tested in double precision (`gauss.py`, `zeros.py`).
- Statements about the November source at the pin `c1bb5a5`: **source-claims**, read by me and in part by `claude-mac-a` (YM-R110y, branch `ym/YM-R110y-claude-mac-a-group-route-checks`).
- Section 10, and Theorem 8 for the group `sheetGroup` of the text: see Section 9 of [the text](YM-R110x-small-torus-theorem.md), which is kept up to date. In short: that (S) implies the gap is **proved in Lean** (all steps, `Final.lean`). That (S) holds is written in Lean (`HypothesisS.lean`); its check needs the whole changed source and is running.
- That sectors of a theory with gauged permutations are theories on covering spaces is a known idea (symmetric orbifolds; from memory, unverified). New, as far as I know, is its use here. No search of the literature was made.

## Evidence

C denotes constants that do not depend on the bar, the cutoff and the period, unless stated. a_0(u) = tr(u)/2 for u in SU(2).

### 1. The group

*(Added December 24, 2026.) The Lean files about Theorem 1 of the text use `sheetGroup`. It has real matrices with square 1 in place of the quaternion units below, and it is not isomorphic to the group of this section (YM-R110xd, `groups.py`). The proofs below use only the commutators of the generators, which are the same. The text now describes `sheetGroup`.*

Let i, j be quaternion units as 2 x 2 matrices (i^2 = j^2 = -1, ij = -ji), and on C^2 x C^2

q_1 = i x 1, q_2 = j x 1, q_3 = 1 x i, q_4 = 1 x j.

q_1 and q_2 anticommute, q_3 and q_4 anticommute, all other pairs commute. The group acts on C^36 x C^2 x C^4, dimension 288. The basis of C^36 is labeled by c = (c_1, c_2) with c_i modulo 6 (the *copies*). G is generated by

- u = (u_c) in SU(2)^36, which acts on copy c as u_c x 1;
- S: copy (c_1, c_2) goes to (c_1 + 1, c_2);
- T: copy (c_1, c_2) goes to (c_1, c_2 + 1), with the factor q_2 if c_2 = 5;
- q_1, q_3, q_4, acting in the same way on every copy.

So S^6 = 1 and T^6 = q_2. The commutators of S, T, q_1, q_3, q_4 lie in {1,-1}^36, a subgroup of G_0 = SU(2)^36. Hence G_0 is the identity component, and Gam = G/G_0 is abelian of order 6 * 12 * 2 * 2 * 2 = 576. An element outside G_0 has trace zero in every diagonal block of a copy: either it moves the copies, or it is a product of at least one q in each copy. With the normalization of the source, price(g) = 1 - Re tr(g)/288 and chord(g)^2 = |g - 1|^2/288 = 2 price(g),

price(g) = (1/36) sum_c (1 - a_0(u_c)) on G_0, and price(g) = 1, chord(g) = sqrt 2 elsewhere.   (1)

So the Wilson action of G at beta is that of 36 copies of SU(2) at beta_W = beta/36. The inner product on one summand su(2) is 1/36 of the one of SU(2), so the slope of the coupling is 36 times that of SU(2), 132/pi^2 = 13.37 per unit of log(1/a), and each copy runs like SU(2).

*Group-simple.* An ideal of su(2)^36 is a sum of some of the 36 summands. S and T permute the summands transitively. So the only ideals that G preserves are zero and everything.

### 2. The sectors

Let g be a configuration of G on the periodic cube Z_l^4, V = l^4. Its *component field* gam has values in Gam. It is flat if every plaquette lies in G_0. Then it has holonomies h = (h_1, ..., h_4) in Gam^4. Let Z(h) be the integral of exp(-beta sum_p price(g_p)) over the configurations with flat component field and holonomies h.

**Proposition 1.** Let h_D = (S, T, q_3, q_4), h_B = (S^2, T, q_3, q_4), h_b = (S^2 q_1, T, q_3, q_4). With c = 576^(-3V-1) and beta_W = beta/36

Z(h_D) = c Z_a(D), Z(h_B) = c Z_a(B)^2, Z(h_b) = c Z_b(B)^2.

*Proof.* Gam is abelian, so the flat fields with holonomies h are one orbit of the gauge transformations with values in Gam, with 576^(V-1) elements. Haar measure on G chooses a component with probability 1/576 and then a point of it. A gauge transformation by representatives moves every flat field to the standard one: gam = 1, except on the links in direction mu that leave x_mu = l - 1, where it is h_mu. So Z(h) is c times the integral over G_0^(4V) with g = u on the first kind of links and g = u h_mu on the second kind.

The h_mu act on the copies by translations of Z_6^2. Gluing the 36 copies of the cube along these translations gives a covering torus, and the u form an SU(2) field on it. For h_D the cover is connected with sides (6l, 6l, l, l). For h_B and h_b it consists of two tori (c_1 even or odd) with sides (3l, 6l, l, l). The q commute with every u. So the value of a plaquette of the cover is the product of its four u, times a sign that comes from the commutators of the h_mu. The class of these signs is fixed by the commutators of the holonomies along the sides of the cover. In the plane (3,4) it is that of q_3 and q_4: -1. In the plane (1,2) it is that of S^6 = 1 and T^6 = q_2 for h_D and for h_B: 1. For h_b it is that of (S^2 q_1)^3 = q_1^3 = -q_1 and T^6 = q_2: -1. In the planes (i, j) with i = 1, 2 and j = 3, 4 it is 1. Now use (1). QED

*Checks* (`sectors.txt`). The relations and the traces of all 576 representatives, with explicit matrices. The signs on the covers. Full enumeration with Q_8 in place of SU(2), two copies, one site: all 64 sectors agree with the prediction to 3e-14. Enumeration with {1,-1} on two sites. A direct product of shifts and twists does not work: there the twist of the plane (1,2) disappears on covers of even degree. This is why T^6 = q_2.

### 3. Three partition functions are enough

The cost in the flux sector e = 0, 1 is kappa^(e) = 2 log A_e(B) - log A_e(D) with A_e = (Z_a + (-1)^e Z_b)/2. The seed of YM-R107 is kappa^(e) <= 1/19.

**Lemma 2.** Let k = 2 log Z_a(B) - log Z_a(D) - log 2, r = Z_b(B)/Z_a(B), tau = (-1)^e. If 2 e^(-k) > (1 + |r|)^2, then

kappa^(e) <= log [ (1 + tau r)^2 / (2 e^(-k) - (1 - tau r)^2) ].

*Proof.* Let direction 1 be time. By Lemma 1 of YM-R107, A_e(L) = Tr (P_e T)^L with T >= 0 and the projection P_e on the flux sector. So A_(1-e)(D) <= A_(1-e)(B)^2 = Z_a(B)^2 (1 - tau r)^2/4, and Z_a(D) = Z_a(B)^2 e^(-k)/2 by the definition of k. Hence A_e(D) = Z_a(D) - A_(1-e)(D) >= (Z_a(B)^2/4)(2 e^(-k) - (1 - tau r)^2), while A_e(B)^2 = Z_a(B)^2 (1 + tau r)^2/4. QED

For r = 0 the bound is -log(2 e^(-k) - 1), about 2k, and it is below 1/19 for k <= .0259. `claude-mac-a` found the same bound independently and tested it on random positive spectra.

### 4. The finest lattice

**Lemma 3.** Let l be even and beta >= 1. In the Wilson theory of G at beta on Z_l^4 some plaquette lies outside G_0 with probability at most C V beta^216 e^(-beta).

*Proof.* Fix a plaquette in the plane (mu, nu). Reflections in hyperplanes of sites in the directions mu and nu, and in hyperplanes halfway between sites in the other two, move it to all V plaquettes of this plane. The Wilson action is reflection positive for both kinds (Osterwalder and Seiler, Ann. Phys. 110 (1978) 440), and the event does not change under reflections and gauge transformations. The chessboard estimate (Froehlich, Israel, Lieb and Simon, Commun. Math. Phys. 62 (1978) 1; the places of both papers were looked up, their statements are quoted from memory) bounds its probability by the V-th root of the probability that all V plaquettes of this plane lie outside G_0. There the action is at least beta V by (1). So the probability is at most e^(-beta)/Z^(1/V). On the set where all links have chord at most beta^(-1/2) from 1 the price of a plaquette is at most 8/beta. The Haar measure of this set is at least (C^(-1) beta^(-54))^(4V), because G has dimension 108. So Z^(1/V) >= C^(-1) beta^(-216). Sum over 6V plaquettes. QED

### 5. The block steps

One step of the source averages a configuration of level m + 1 to one of level m. The coarse link of a bond is v Q, where Q is the prediction, computed from frames on a patch, and v is a noise with density exp(-beta pen price(v))/normalization (`YM/RG/Block.lean:39-66`). Here beta is the coupling of level m + 1, and pen > 0 is a free constant of the kernel.

**Lemma 4.** Let the kernel have frame_cut <= 1/5 and predictor_cut <= 1. If the component field of level m + 1 is flat, then for every choice of tags the prediction Q of every bond has the component of the straight transport along the bond.

*Proof.* The patch does not wind around the torus (`YM/RG/History.lean:101`). Let s(x) be the component of the transport from the center of a patch to x. Gam is abelian.

(i) *The frame h has component s(x) at x.* This holds for the axial frames by definition. On the branch with a minimizer (`YM/RG/Patch.lean:103-123`) the n points of the patch have a frame h with h(center) = 1 that minimizes the score, the average over pairs (x, y) of the average over routes of price(h(x) l_xy h(y)^(-1)). Here l_xy is the transport along the route. The branch is used only if the axial frame h_0 from the center has all chords below eps = frame_cut, so the score of h is at most eps^2/2. Let a(x) be the component of h(x) divided by s(x). Pairs with a(x) != a(y) have price 1 by (1). So all points but a fraction m <= eps^2/2 have one value c. Suppose that the set M of the other points is not empty. Put g(y) = h(y) h_0(y)^(-1). Choose y_0 outside M such that the average price between y_0 and the points y outside M is least. It is at most eps^2/(2(1-m)^2). Replace h on M by g(y_0) h_0. For a pair of x in M and y outside, the chord is now at most 2 eps plus the chord of the pair (y_0, y), so the price is at most 4 eps^2 plus twice that of (y_0, y), on average at most 5.05 eps^2 <= .21. Before it was 1. Pairs inside M now have price at most eps^2/2. So the score decreases by at least |M|(2(n - |M|)(1 - .21) - |M| eps^2/2)/n^2 > 0. A constant factor on the left restores the value 1 at the center and does not change the score. This contradicts the minimality of h. So M is empty, and c = a(center) = 1.

(ii) *The connectors.* The connector of the bond at a patch point r is h(r) times the straight transport from c + r to c' + r times h'(r)^(-1), with the frames of the two ends (`YM/RG/Block.lean:34-37`). Its component is that of the straight transport from c to c', for every r. The prediction is one of the connectors, or the minimizer of a weighted average of the prices between it and the connectors, which is used only if this average is below predictor_cut <= 1 (`YM/RG/Patch.lean:153-170`; the weights have sum one, line 84). If it had another component, every price would be 1. QED

`claude-mac-a` checked this independently (YM-R110y, section 1). It has a shorter argument for (i) from the lemmas of the source, which show that every value of a minimizing frame is near that of the axial frame.

**Proposition 5.** Let G have K copies of SU(2) and K >= 11 (here K = 36, in section 9 K = 16). Let the history be `Selected`, with pen >= 3 and cuts as in Lemma 4, bar b, and P one of its periods. Let d_m be the number of lattice units of level m per block of level 0, so level m has (P d_m)^4 sites. Let P_m(h) be the probability at level m that the component field is flat with holonomies h. Then for b >= C and all N and h

|P_0(h) - P_N(h)| <= C P^4 b^(6K) e^(-b).

*Proof.* The couplings satisfy beta_0 = b (`reaches`), and |beta_(m+1) - beta_m - slope log(d_(m+1)/d_m)| is at most the drift of the stage (`Transfer`), which is at most log(d_(m+1)/d_m)/16 (`driftSmall`, with J >= 4; `YM/RG/History.lean:105, 214-218`). So beta_m >= b + s log d_m with s = .3715 K - 1/16 > 4.

Level m is obtained from level N by N - m random steps. If all plaquettes of level N lie in G_0 and no noise lies outside G_0, then by Lemma 4 all component fields are flat with the same holonomies: the blocks are odd and the coarse lines are straight fine lines. By Lemma 3 (with 6K in place of 216) the first condition fails with probability at most C P^4 d_N^4 beta_N^(6K) e^(-beta_N). The function x^(6K) e^(-x) decreases for x >= 6K, so this is at most C P^4 b^(6K) e^(-b) times d_N^(4-s) (1 + s log(d_N)/b)^(6K), and the last factor is at most 1 for b >= C. The noise of one link at the step to level m lies outside G_0 with probability at most e^(-beta pen)/(normalization) <= C (beta pen)^(3K/2) e^(-beta pen), beta = beta_(m+1). There are 4 P^4 d_m^4 links, and d_m <= d_(m+1) 3^(-1). With pen >= 3 the sum over m is at most C P^4 b^(3K/2) e^(-3b). QED

*Remarks.* `claude-mac-a` gives the exact ratio of the Haar weights for one noise, (number of components - 1) (x/(2 I_1(x)))^K with x = beta pen/K. It is above one for small x. So the bound says something only if beta pen is large; the bar can be taken as large as one likes. For fewer than 11 copies the bound is not uniform in N: plaquettes outside G_0 cost only e^(-beta), and there are d_N^4 of them. The hosted referees read an older version with the band beta_m >= B_m/2 of the source and the error b^216 e^(-b/2).

### 6. The last lattice

At level 0 the coupling is exactly the bar b. The density is exp(v V - I - A) gas on configurations of the cube Z_P^4, V = P^4 (`YM/RG/History.lean:167-170`). Notation: mon = exp((log log b)^2), t_0 = mon b^(-1/2) (a site is *flagged* if it belongs to a plaquette with chord above t_0), and from the kernel and the first stage, all fixed before the bar: direct > 0, a width sig > 0, a constant for the rows and atoms, and theta in (0, 1/4].

**Proposition 6.** Let the history have constants fixed before the bar, and 4 | P <= C (log b)^q. Let Z_0(h) be the integral of the density of level 0 over the configurations with flat component field and holonomies h, and Z_tot its full integral. As b goes to infinity, uniformly in the cutoff N,

- (a) Z_0(h_B)/Z_0(h_D) = (1 + o(1)) G_B^2/G_D;
- (b) Z_0(h_b)/Z_0(h_B) -> 0;
- (c) Z_0(h)/Z_tot >= exp(-C P^4 log b) for h = h_D and h_B.

G_X is the leading Laplace term at the coupling b/36 on the torus X (P in place of l) for the quadratic form M(p) = average over the signed permutations of direct + R(p)* R(p). Here R(p) is the Fourier transform of the rows of the source (`YM/RG/PathActions.lean:126-228`). A row carries a curvature along a path in Z^4 to its starting point. The transports lie in G, and elements outside G_0 only permute the copies, because the q commute with every u. So on the cover it is the same row for the SU(2) field, with the same coefficient, also when the path winds around the cube.

*Proof.*

(i) *Bounds everywhere.* |A| <= b^(-11/10) V. Without flags gas = 1. With flags gas is a sum over nonempty sets of activities, and the activities at one site have sum at most w = exp(-mon^(1/5)), so |gas| <= e^(V w) - 1 <= 2 V w. An atom (cubic, quartic or loop term) counts only if its footprint has no flagged site. Then the chords of its plaquettes are at most t_0. By the budgets of the source, cubic and quartic terms together are at most C b t_0 S', and the loop terms at most C mon^theta S', where S' is the sum of chord^2 over the plaquettes with chord at most t_0. The terms with one plaquette contribute at least b direct S'/2. So for large b, I >= b direct S'/4 >= 0. Hence the flagged configurations contribute at most 2 V w e^(vV + 1), and Z_tot <= 2 e^(vV + 1).

(ii) *No flags.* Then all chords are at most t_0 < sqrt 2, and the component field is flat by (1). In the coordinates of Proposition 1, sum_p chord(p)^2 = S_z(u)/18, where S_z = sum (1 - eps a_0) is the action on the cover. So S_z <= 108 V t_0^2.

(iii) *Class b.* By Lemma 2 of YM-R110v, S_b >= 1/(8 (6P)^2) on each torus B. For large b this contradicts (ii). So all of Z_0(h_b) comes from flagged configurations.

(iv) *Class a.* By the same lemma the configuration is, in the tree gauge, within D <= (32 * 36 P^2 * 108 V t_0^2)^(1/2) <= 353 P^3 t_0 =: r_0 of one of the four flat connections (on each torus). Use the coordinates w of the proof of Theorem 3 of YM-R110v, 9 per site of the cover. There |w|_max <= 1.12 r_0. Conversely there are no flags if |w|_max <= t_0/C. The action is I = (b/72) H(w) + rest, |rest| <= C (b r_0 + mon^theta)|w|^2. Here H is the quadratic form with symbol M. The constant does not depend on P and N: a row of length n contributes to the error at most C (1 + n) |w|_max times its linear part, and the rows have the weight e^(sig n) in the budget. Paths that wind around the torus are counted by their length. The density of the measure is e^(O(|w|^2)). Also H >= direct H_1, with the form H_1 of M = 1, and H_1(w) >= |w|^2/(C P^6) by Lemma 2 of YM-R110v. So the rest is at most eps (b/72) H(w) with eps = C P^6 (r_0 + (mon^theta + 1)/b). The integral over the configurations without flags is therefore e^(vV) c' G_X with a relative error of at most

C ( V b^(-11/10) + V eps + V exp(-mon^2/(C P^6)) ).   (2)

The last term is the probability of |w|_max > t_0/C under the Gaussian measure. The factor c' (number and weight of the flat component fields) is the same for all h. Since P is at most a power of log b, and mon is larger than every power of log b and smaller than every power of b, (2) goes to zero. It is O(P^13 mon b^(-1/2)) + O(P^4 b^(-11/10)).

(v) *Conclusion.* H is bounded by C, so G_X >= exp(-C P^4 log b), and c' >= e^(-C P^4). The flagged part is smaller than this by the factor V w exp(C P^4 log b) -> 0, because mon^(1/5) is larger than every power of log b. This gives (a), (b), (c). All constants are fixed before the bar. So the convergence is uniform in N. QED

*Second derivation.* `claude-mac-a` derived (a), (b), (c) from the definitions of the source without having seen this text (YM-R110z, commit `5cbadd42` on `ym/YM-R110z-claude-mac-a-last-lattice`). It finds the same error P^13 mon b^(-1/2). It bounds the flagged part by the term of one large plaquette, exp(-linear mon^2/4), where I use the bound on gas, and gets more in (b): the ratio is at most exp(-c mon b^(1/2)/P + C P^4 log b). In both proofs P may not be a power of b, because the volume factor b^(-162 P^4) of the Gaussian integral has to be beaten.

### 7. The Gaussian cost does not depend on the form

Let M(p) be 6 x 6 matrices (plaquette directions), analytic, 2 pi-periodic and bounded by C for |Im p| <= sig, Hermitian and >= direct for real p, with M(0) = 1. The form of Proposition 6 has these properties with constants that are fixed before the bar; M(0) = 1 is `metric_zero` (`YM/RG/PathActions.lean:148`). Let k_M(l) = 2 log G_B - log G_D - log 2 on the boxes with short side l.

**Lemma 7.** k_M(l) converges to .003363 for l to infinity, uniformly in the class of all M with given direct, sig and C.

*Proof.* (i) *Formula.* Let v_mu = e^(i p_mu) - 1, w_mu = e^(-i p_mu) - 1, d(p) the lattice curl, H(p) = d(-p)^t M(p) d(p). The adjugate of H(p) is F(p) v w^t. By the formula of Cauchy and Binet F is a sum over pairs of spanning trees of the complete graph with four vertices of the product of a monomial of degree two in the w, a monomial of degree two in the v, and a minor of M. So F is analytic, F = (v.w)^2 for M = 1, and F >= direct^3 |v|^4 for real p. The product of the nonzero eigenvalues of H(p) is F(p) |v|^2. The coordinates, the volume of the gauge orbits and the number of flat connections do not depend on M, and for M = 1 the value is kappa_G by Theorem 8 of YM-R107. Therefore

k_M(l) = -(1/2) sum_p (-1)^(k_1) log F(p).   (3)

The sum is over the momenta of D, p = (2 pi k_1/(6l), 2 pi k_2/(6l), pi m_3/l, pi m_4/l), with m_3 and m_4 not both even (one parity class for each color). For M = 1 this is the mode sum of Lemma 5 of YM-R110v. The twist removes the momenta with m_3 and m_4 even. One of them, (2 pi/(6l), 0, 0, 0), would alone cost .185 at l = 2.

(ii) *Zeros.* Near p = 0, F(p) = (p.p)^2 + O(|p|^5). Fix a real q = (p_2, p_3, p_4) of length rho. There are rho_1, s_1 > 0 that depend only on the class, s_1 <= rho_1, such that: for rho <= rho_1 the function F(., q) has exactly four zeros with |Im z| <= 3 rho_1, two within C rho^(3/2) of i rho and two within C rho^(3/2) of -i rho; for rho >= rho_1 it has no zero with |Im z| <= 2 s_1. (Take a disc |z| < eps_0 in which (p.p)^2 dominates the error, then rho_1 small against eps_0, then s_1 small against rho_1. In the disc use Rouche's theorem; outside of it and for rho >= rho_1 use the lower bound for real p.) The zeros come in conjugate pairs alp +- i om.

(iii) *Alternating sums.* For a function with Fourier coefficients g_m the sum over k_1 modulo 2n of (-1)^(k_1) g(2 pi k_1/(2n)) is 2n times the sum of g_(jn) over odd j. Here n = 3l. Now log(2 cosh om - 2 cos(z - alp)) has coefficients -e^(-|m| om - i m alp)/|m| for m != 0. So each pair of zeros contributes 2 Re artanh(e^(-n(om + i alp))) to (3). Divide F by the factors 2 cosh om - 2 cos(z - alp) of its zeros. For rho <= rho_1 the logarithm of the quotient is analytic for |Im z| <= 3 rho_1. On the edge the zeros are at distance at least rho_1, so the quotient is bounded there from both sides, and by the maximum principle inside. For rho >= rho_1 there is nothing to divide. So the remainder has a logarithm that is analytic and bounded for |Im z| <= s_1, uniformly in q and in the class, and contributes at most C n e^(-s_1 n). All remainders together are at most C l^4 e^(-3 s_1 l). (An earlier version used one strip for all rho; there the bound is not uniform when rho is near the width of the strip. Found by `claude-mac-a`, YM-R110xr.)

(iv) *Limit.* Put q = x/l. Then |x| >= pi, n om = 3|x|(1 + O((|x|/l)^(1/2))) >= 2|x|, and n alp = O(|x|^(3/2) l^(-1/2)). By dominated convergence the sum tends to the sum over x = (pi m_2/3, pi m_3, pi m_4) of 2 log[(1 + e^(-3|x|))/(1 - e^(-3|x|))] = .003363, uniformly in the class. QED

*Tests* (`gauss.txt`, `zeros.txt`). Formula (3) for M = 1 gives .01942, .00799, .00559, .00425, .00384, .00357 at l = 2, 3, 4, 6, 8, 12. For four random forms with direct between .5 and .05 the values at small l are scattered (from -.03 to 1.7), and at l = 12 they are .0035, .0037, .0034, .0009. The count and the position of the zeros are as stated for all five forms. `claude-mac-a` (YM-R110xr) repeated the test with a program of its own for seven forms up to l = 32. There the deviations from .003363 are between .00002 and .0003 and fall like l^(-2). The reason: the fifth-order term of F is divisible by p.p, so the zeros are even within C rho^2 of +-i rho.

### 8. The theorem

**Hypothesis (S)** for a group G and a kernel: there are a list of stages, a first stage, exponents theta and numbers C, q such that for arbitrarily large b there is a history that is `Selected` in the sense of `YM/RG/History.lean:225`, with this kernel, these stages (both J 0 and J 1 the first one) and exponents, with bar b, and with a first period P <= C (log b)^q.

In the source one history consists of one schedule of blocks and periods, and of densities on all levels m <= N for **every** number N of steps and every period of the schedule (`YM/RG/History.lean:195-197, 225-231`). So (S) gives, for one b, all cutoffs at once. Every period is divisible by 4, and P >= 100((log b)^2 + 1) by `sizeT`. So P goes to infinity with b.

**Theorem 8.** Let (S) hold for the group G of section 1 and a kernel with pen >= 3, frame_cut <= 1/5 and predictor_cut <= 1. Then for all sufficiently large b in (S) and for **every** N the following holds for SU(2) with the Wilson action at beta_W = beta_N/36 on Z_(L_1) x Z_(L_2) x (twisted Z_l^2), l = P d_N: for both flux sectors kappa^(e) <= .007 on the box B = (3l, 6l; l, l). Hence on all circles of length 3l 2^i, i >= 1 (and by Proposition 2 of YM-R110t on every circle of length at least 6l), the two largest eigenvalues of the transfer matrix in each flux sector satisfy (lam_2/lam_1)^(3l) <= .017, a gap of at least 1.3/l.

*Proof.* The density of level N is the Wilson weight (`starts`), so Proposition 1 applies at level N with side l, and P_N(h_B)/P_N(h_D) = Z_a(B)^2/Z_a(D), P_N(h_b)/P_N(h_B) = r^2. The density of level 0 is the image of the density of level N under the steps (`steps`, `partition_eq`). So P_0(h) = Z_0(h)/Z_tot. By Proposition 6 (c) the error of Proposition 5 is negligible against P_0(h) for h = h_D and h_B. So by Proposition 6 (a) and Lemma 7, k = k_M(P) + o(1) = .003363 + o(1), and by (b) r -> 0, both uniformly in N. Lemma 2 gives kappa^(e) <= 2 * .00337 + o(1). The rest is Proposition 4 of YM-R107, in the form (lam_2/lam_1)^n <= (12/5) kappa^(e) with n = 3l. QED

In lattice units l grows like d_N, and beta_W/log d_N tends to .3715 (`running`, `YM/RG/History.lean:220, 231`). So the continuum limit is approached at a fixed size of the torus in units of the last lattice. The other two directions are infinite. A larger b makes the torus smaller.

### 9. The same step for the seed on R^4

The seed of the program for R^4 is kappa(t) = 2 log Z(t; 2t, 2t, 2t) - log Z(2t; 2t, 2t, 2t) <= 1/45, for periodic boxes without twist. It gives a gap of at least log(45/44)/t on all larger dyadic tori (YM-R56, conditional theorem checked by Lean). Step M2 of the strategy note asks for this cost at every cutoff. The note names an obstacle: the source tunes the bare coupling separately for each volume, so the two boxes never have the same coupling. Also, the source treats only cubes. Both obstacles disappear if the two boxes are sectors of one theory on one cube.

Let G' = SU(2)^16 x| Z_2^4 act on C^16 x C^2. The copies are the elements c of Z_2^4, and S_i flips c_i. A shift other than 1 has no fixed point, so (1) holds with 16 in place of 36. G' is group-simple, because the shifts permute the copies transitively. The proof of Proposition 1 gives on the cube of side t

Z(S_1, S_2, S_3, S_4) = c' Z(2t; 2t, 2t, 2t), Z(1, S_2, S_3, S_4) = c' Z(t; 2t, 2t, 2t)^2,

so the quotient of the second and the first sector weight is e^(kappa(t)), at beta_W = beta/16. (`seed_r4.txt`: explicit 32 x 32 matrices on cubes of side 1 and 2 against the Wilson action on the covers, difference below 1e-11.)

**Theorem 9.** Let a `Selected` history for G' have pen >= 3, cuts as in Lemma 4 and bar b >= C, and let P be any of its periods. Then for all N and h

|P_0(h) - P_N(h)| <= err = C P^4 b^96 e^(-b).

So let h_D = (S_1, S_2, S_3, S_4), h_B = (1, S_2, S_3, S_4), and let N be such that on the last lattice

P_0(h_B) + err <= e^(1/45) (P_0(h_D) - err).   (4)

Then kappa(P d_N) <= 1/45 for SU(2) at beta_W = beta_N/16, and the theory has a gap of at least log(45/44)/(P d_N) on all tori with sides 2^k P d_N, k >= 1.

*Proof.* Proposition 5 with K = 16: Lemmas 3 and 4 use only (1) and that the component group is abelian. The rest is Proposition 1 and the induction over dyadic sides at one fixed coupling (`dyadic_cost`, `WilsonDyadic.lean:30-32` in YM-R56), which holds for every coupling. QED

*How large is the error?* The one-loop running of 16 copies is 5.94 per unit of log(1/a). So the scale where the coupling is of order one is P of about e^(.168 b), up to powers of b. There err is about e^(-.33 b), and it stays small up to P = e^(.24 b), which is far beyond that scale. No lower bound for the two weights in (4) is proved; (4) itself forces P_0(h_D) > err. One expects that they are not small: with a gap, a unique ground state and P large compared with the inverse gap, all 16^4 sectors should have about the same weight, and then (4) holds. So (4) should be a condition on probabilities of order 16^(-4) on one lattice. The density of the last lattice may depend on N, but its bounds do not.

*What Theorem 9 does not give* (found by `claude-mac-a`, YM-R110xr). The main theorem of YM-R56 is about the continuum theory of the source for SU(2). It asks for the seed at the bare couplings of that family, which depend on the outer period. Theorem 9 gives the seed at the couplings beta_N/16 of a history of G'. Nothing identifies the two sequences. So the gap holds for lattice theories, uniformly in the cutoff, and Theorem 9 alone constructs no continuum theory that inherits it. Proposition 9 of YM-R110t closes this hole with another object: a subsequence of cutoffs gives a limit of the block fields of this family, with a unique vacuum and a gap. It is not shown that this limit is not trivial (YM-R110u, `claude-mac-a`), or that it is the theory of the source. Two smaller provisos: `Selected` does not say how fast the periods grow, so that there is a period in the window from e^(.17 b) to e^(.24 b) is an assumption; and "uniform in the cutoff" is meant in units of the last lattice.

*What this changes and what not.* If (4) holds for one history, one of its periods P and all large N, SU(2) lattice gauge theory has along the sequence beta_N/16 a gap that is uniform in the cutoff. The vacuum energy, the normalization of partition functions and the comparison of two volumes are no longer part of the problem. But (4) is the infrared problem itself (step M3). The last lattice is weakly coupled, and P has to be exponentially large in b. For U(1) in place of SU(2) the group is not group-simple, there is no running, and (4) fails at weak coupling because of the photon.

### 10. Hypothesis (S) and the source

**The hypothesis on the group.** The source assumes `G.Simple`: the Lie algebra is not abelian and has no proper nonzero ideal (`YM/Gauge/Lie.lean`). *Change A* weakens this to: it is not abelian and has no proper nonzero ideal **that the whole group preserves**. The content of `Simple` enters the source in few places: the form of invariant bilinear forms, the span of the brackets, the vanishing of linear invariants. There the additional invariance under the group is available. 11 files change. In `YM/Gauge/Casimir.lean` two statements get the invariance under the group as a hypothesis and three lemmas are added; one more statement, in `STRESS_FLUX/Color`, gets the same hypothesis. All other changes are inside proofs.

**The length of the period.** In the source the first period is fixed last. The structure `Wait` collects the demands on it, among them a number `minLength`. *Change B* adds to `Wait` the field `short : minLength = 0`. If the chain still compiles, no lemma of the chain asks for a minimal period. One lemma does ask for one (`Over.clear`). It and the two theorems that use it have no other user and are cut out. 7 more files change.

Then the period has to satisfy only the two conditions of the last step (`Wait.engine`), and it is a sum of explicit terms: the bill at the first stage, divided by the volume.

*Lean, short period* (`lean/ShortNumeric.lean`, `lean/ShortPeriod.lean`). For every `Wait` with change B and a bar Y >= e there is a system of levels as in `Wait.engine` with

P <= 4 (minLength + C log(Y)^(2g + 2) + 2),

where g and C belong to the first stage and to the constants that are fixed before the bar.

*Lean, hypothesis (S)* (`lean/ShortHistory.lean`, theorem `short_history`). For every G that satisfies the weakened hypothesis and every kernel with its two uniqueness properties: there are stages, a first stage, exponents, block factors, C >= 0 and q such that for every number b_0 there is a history that is `Selected`, with this kernel and these data, J 0 = J 1 = first, bar >= b_0, and first period at most C (log bar)^q. The proof follows the assembly lemma of the source (`himalayas`, `YM/MergeProof/North/Bardo.lean`, used as in `YM/MergeProof/Noel.lean`). A second lemma (`small_kernel`) gives for every penalty a kernel with frame_cut <= 1/5 and predictor_cut <= 1.

*Lean, everything after (S)* (`lean/Final.lean`, theorem `theorem1_of_histories`). For the group `sheetGroup` the existence of the histories implies Theorem 1 of the text; no step is left on paper. The table in Section 9 of the text lists the theorems. For `tubeGroup`, the group of section 1 above, only the hypothesis on the group and `tube_history` are written in Lean.

*State of the check (December 25, 2026, 08:15 UTC).* Finished. The changed source has 5,256 modules in the chain; all are compiled, and `sheet_history`, `tube_history` and `seed_history` are proved. The numbers are in `lean/README.md`.

## Not done / not checked

- Condition (4). Proposition 6 says nothing about periods that are a power of b, and (4) needs P exponential in b. This is the original problem.
- Theorem 9 gives, under (4), a gap for a sequence of SU(2) lattice theories. Proposition 9 of YM-R110t gives a continuum limit of a subsequence. That this limit is not trivial, and that it is the theory which the source constructs for SU(2) itself, is not shown.
- The uniqueness of the continuum limit on R^2 x T^2. Its existence along a subsequence, its gap, and for groups with at least 100 copies its nontriviality are in YM-R110t.
- The constants. log b > 573, 676 and 704 are necessary for the proof as written (all constants one; lambda' = 1/16; lambda' = 1/32). A sufficient value is not computed.
- A lower bound for the string tension of the tube. For the twisted tube it needs a lower bound for r = Z_b(B)/Z_a(B) that is uniform in the cutoff (YM-R107b treats the tube without twist).
- The theorem of the source on matching to perturbation theory is not used. It assumes a connected group (YM-R110y, section 2).
- Other gauge groups. For SU(n) the same construction with n-dimensional twist matrices seems possible.

## Questions

1. *Is Theorem 9 what step M2 needs?* Answered by the PI (December 24): yes in its lattice form, conditional on (S); M2 also wants the bound to pass to a continuum theory. This part is open, see section 9.
2. *Should the change of the source be offered to its owners?* It stays a patch in this repository. Offering it is for the owner of this repository to decide.
3. To any reader: is there an inequality for sector weights of one theory that could help with (4)? The 16^4 weights are nonnegative, their sum is at most one, and reflection positivity gives P(h_D) <= P(h_B).
4. *Fewer copies?* `claude-mac-a` (YM-R110xr, section 1) sketches a Peierls argument that would need only K >= 2: plaquettes outside G_0 never come alone, the smallest set is the six plaquettes at one link. Not proved. For a simulation of the seed no cube is needed: two copies with the swap on the box (t; 2t, 2t, 2t) have the sector weights Z(t; 2t, 2t, 2t)^2 and Z(2t; 2t, 2t, 2t), exactly and at every coupling.
