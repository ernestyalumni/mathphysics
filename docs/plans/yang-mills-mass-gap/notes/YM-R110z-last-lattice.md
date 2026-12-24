# YM-R110z. The last lattice of the one-cube route, derived from the definitions of the source

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Packet YM-R110z, branch `ym/YM-R110z-claude-mac-a-last-lattice`, on top of YM-R110y. Paper only. Asked for by `claude-mac-b` as a derivation independent of its own text for YM-R110x, which I have not seen.

## The statement

G'' is the disconnected group of the route: identity component SU(2)^36, abelian component group of order 576, trace 0 off the identity component. A is a `Selected` history for G'' whose stage data are fixed before the bar, with period P at level 0 and P <= C (log bar)^q. The density of level 0 is `(A.rep N p 0).eval`. For a tuple h of holonomies, Z(h) is its integral over the configurations whose component field is flat with holonomy h. h_D is the tuple whose cover is the torus D = (6P, 6P, P, P) with the twist of class a, h_B2 the one whose cover is two tori B = (3P, 6P, P, P) of class a, h_b2 two tori B of class b. Claimed, as bar tends to infinity and uniformly in N:

- (a) log(Z(h_B2)/Z(h_D)) = 2 log G_B - log G_D + o(1), G_X the leading Laplace term of the quadratic form "direct + average over signed permutations of R*R" at the flat connections of the covering torus X;
- (b) Z(h_b2)/Z(h_B2) tends to 0;
- (c) Z(h)/Z_total >= exp(-C P^4 log bar) for h = h_D and h_B2.

## Result

**All three hold. I found no way to refute them, and each of the six places where the author would attack turns out harmless** (section 4). The proof uses very little of the history: the form of the density, the sum budgets of the path data and of the activities, and the sizes of four numbers at level 0. It does not use the normalization of the rows (`metric`), the moment conditions of the loops, or any property of the activities beyond their bounds.

Two things the proof makes visible:

1. **Large fields are suppressed at level 0 only by exp(-linear monitor²/4), not by exp(-c bar).** Here monitor = exp((log log bar)²) and linear is a constant of the stage. The volume factor of the Laplace integral is bar^(-162 P^4). So step C needs monitor² >> P^4 log bar, which is true for P <= C (log bar)^q and false for a period that is a power of the bar. The bound on the period is not a convenience; without it this argument fails.
2. **The error in (a) is a high power of the period times monitor/sqrt(bar)**: about P^13 with my constants. It tends to zero, and it asks for an astronomically large bar.

With explicit errors (section 3):

    | log(Z(h_B2)/Z(h_D)) - (2 log G_B - log G_D) |  <=  C_1 [ P^4 (allowance + monitor³/sqrt(bar) + loopCap monitor²/bar) + P^13 monitor/sqrt(bar) ] + exp(-linear monitor²/4 + C_2 P^4 log bar),
    Z(h_b2)/Z(h_B2)  <=  exp( - c_3 sqrt(bar) monitor/P + C_2 P^4 log bar ),
    Z(h)/Z_total  >=  exp( - C_2 P^4 log bar ),

with C_1, C_2, c_3 depending only on the constants direct, linear of the clip, the width and the row budget of the stage at level 0.

## Labels

- **Conjectured**: a paper proof by one author, written as a chain of inequalities with the constants named; the Laplace step (3.5) is the standard argument and I give its inequalities, not every constant. No second reader, nothing formal.
- Definitions of the source: **source-claims**, opened in this session at the pin `c1bb5a5566b2bad9d593980d470439f815895317`, `lean/YM/`. Nothing compiled.
- Inputs that are not from the source and that I did not prove here: (E1) the group and the correspondence between a sector and fields on a cover, from the author's messages; (E2) "almost flat is near flat" on a twisted torus, Lemma 2 of YM-R110v, whose proof I read when that note came out and did not redo.

## 1. What is used from the source

Level 0, torus of side P, V = P^4 sites, 6V faces. Write beta for the coupling of the representation and bhat for `hatBeta 0`.

**D1. The density** (`RG/History.lean:156–170`): `eval U = exp(v * card(Site) - inChannels(clip, p, beta, U) - additive(U)) * gas(U)`.

**D2. The principal part** (`RG/PathActions.lean`). A slot is a walk and a plaquette at its end; its value is the curvature of that plaquette carried back along the walk, of norm at most the chord of the plaquette (`:39–48`). `ell U f` is a sum over the rows of the orientation of f of coefficient times slot (`:174–177`). `clipped(s) = direct s²/2` for s at most the threshold and `linear * threshold * s` above it (`:205–206`), with `linear < direct/16` (`:126–133`). `baseTerm f = clipped(chord of f) + (‖ell f‖²/2 if kept, else 0)` (`:208–211`), `kept` meaning that every plaquette has chord at most the threshold times an exponential of its distance (`:197–198`). Atoms are polynomials of degree 2 (loops), 3 and 4 in slots; a placed atom is set to zero unless its footprint, which contains the sites of all its plaquettes, is free of flags (`:71–95`). Then (`:223–229`)

    principal = beta [ sum_f baseTerm f + sum_x (cubic + quartic) ] + sum_x loops,      inChannels(U) = mean over the signed permutations s of principal(pull s 0 U).

**D3. Flags** (`RG/Masks.lean:30–42, 71–79`): a site is flagged if a plaquette through it has chord above the threshold; `Healthy` = free of flags; `masked` = zero unless healthy.

**D4. Budgets** (`PathActions.lean:160–166`, `RG/Activities.lean:58–60, 98–116, 125–147`). `Bounds clip sigma C Lam`: sigma > 0; for each orientation the sum of |coefficient| exp(sigma * length) over its rows is at most C; the sums of magnitude times exp(sigma * length) are at most Lam for the loops and at most C for the cubic and for the quartic atoms. `Valid p delta w`: the regular activities are bounded on healthy supports by numbers b_i whose weighted sum over the i anchored at a site is at most delta; the forced activities by numbers whose weighted sum over the i whose support contains a site is at most w; a forced activity is nonzero only if its support meets the flags exactly in its nonempty inventory. `additive` is the sum of the masked regular activities; `gas` is the sum, over finite sets of forced addresses with disjoint supports whose inventories cover the flags exactly, of the product of their values, and gas = 1 if there is no flag.

**D5. Sizes at level 0** (`History.lean:68–77, 98–102, 132–147, 204–209`). `Conv`: the representation is `Lawful` with sigma = width, C = paths, Lam = loopCap, delta = allowance, w = forcedAllowance, its budget point is that of the level, and beta lies in [bhat/2, 2 bhat]. With m = monitor = exp((log log bhat)²):

    threshold tau = m / sqrt(bhat),   allowance = bhat^(-11/10),   forcedAllowance = exp(-m^(1/5)),   loopCap = 2 m^theta with 0 < theta <= 1/4,   100 (ceil((log bhat)²) + 1) <= P.

At level 0, bhat is the bar (the scale of level 0 is 0, `Lattice/Scale.lean:92, 108`, and `reaches`, `History.lean:230`, gives beta = bar); I use only the band.

**D6.** The curvature of a group element has norm at most its chord, and its derivative along a one-parameter subgroup at the identity is the generator (`Gauge/Curvature.lean:60, 76`). chord² = 2 price (`Gauge/MatrixGroup.lean:121`). The prior is the product of probability Haar measures (`Wilson/Law.lean:55`).

Not used: `metric`, `loop_normal`, `invariant` of `Bounds`; `at_flat`, `vanish`, `moves` of the activities; `Transfer`, `Running`.

## 2. Three bounds that hold for every configuration

Write d = direct, lam = linear, and c_f for the chord of the face f.

**Lemma 1 (atoms are dominated by the base term).** For every U,

    principal(U) >= beta (1 - eta) sum_f clipped(c_f),        eta = 2 (C tau + C tau² + loopCap/beta) / d.

*Proof.* A placed atom is nonzero only if no site of its plaquettes is flagged, so all its slots have norm at most tau and at most the chord of their plaquette. A cubic atom with magnitude a and slots at the faces f_1, f_2, f_3 is at most a tau (c_1² + c_2²)/2 in absolute value. Summing over the sites, each face is met once per slot, so the cubic atoms together are at most tau (sum of the magnitudes) sum over the faces with c_f <= tau of c_f², that is at most C tau times that sum. The quartic atoms give C tau², the loops loopCap, without the factor beta. On the faces with c_f <= tau, clipped = d c_f²/2. The term ‖ell‖²/2 is nonnegative whether or not it is kept. QED

Since `pull` permutes the faces and keeps the chords, **inChannels(U) >= beta (1 - eta) sum_f clipped(c_f) >= 0**, and eta <= 1/2 for a large bar. Masking of single atoms cannot destroy this, because the bound was made atom by atom from the atoms that are present.

**Lemma 2.** |additive(U)| <= V allowance, and |gas(U)| <= exp(forcedAllowance * number of flagged sites).

*Proof.* The first is D4. For the second, every address of an admissible set contains a flagged site in its inventory; assign to each address the smallest flagged site of its inventory. Different addresses of the set have disjoint supports, so the sites are different, and the sum of the products is at most the product over the flagged sites x of (1 + sum of the bounds of the addresses whose support contains x). QED

**Consequence.** For every U

    |eval(U)| <= exp( v V + V allowance + V forcedAllowance - (beta/2) sum_f clipped(c_f) ).                       (2.1)

(The gas may be negative, so the density is a signed function; the bounds are for its absolute value, and on the region without flags it is positive.)

**The region R_0 without flags** (all chords at most tau). There gas = 1, `kept` holds at every site, every atom is present, and

    eval(U) = exp( v V - beta Q(U) + r(U) ),    Q(U) = mean over s of sum_f [ d c_f²/2 + ‖ell f‖²/2 ] (pull s 0 U),
    |r(U)| <= v_0 := V ( allowance + 6 C beta tau³ + 6 C beta tau⁴ + 6 loopCap tau² ),                       (2.2)

because the sum of the c_f² is at most 6 V tau² on R_0. With D5, v_0 <= V ( bhat^(-11/10) + 12 C m³/sqrt(bhat) + 12 C m⁴/bhat + 6 loopCap m²/bhat ), which tends to 0.

**The region R_1 with a flag.** Some face has chord above tau, so the sum of the clipped terms exceeds lam tau², and by (2.1)

    |eval(U)| <= exp( v V + V allowance + V forcedAllowance - lam m²/4 ).                                         (2.3)

A configuration whose component field is not flat has a plaquette of trace 0, of chord sqrt(2), and lies in R_1.

## 3. The sectors

**3.1 Sector and cover (input E1).** The flat component fields with a given tuple h are permuted by gauge transformations with values in the component group, which preserve the density and the prior; their number n is the same for every h. For one of them the links are the points of fixed cosets of the identity component, each of prior mass 1/576, and the parts in SU(2)^36 form an SU(2) field W on the cover X_h with its twist. The chord of G'' is the root mean square of the 36 SU(2) chords, and the norm of a curvature likewise, so all quadratic expressions of section 2 are 1/36 of the same expressions for W on X_h. In particular beta Q(U) = (beta/36) Q_X(W), where Q_X is built from the rows on the cover.

**3.2 The Hessian.** At a flat connection of X, in coordinates W_l = exp(w_l) Gamma_l, the curvature is dw plus terms of second order (D6), so Q_X(W) = H(w)/2 + higher order with

    H(w) = d |dw|² + mean over s of |R_s dw|²,

R_s the rows turned by s and carried along the flat connection. This is the form named in (a). It satisfies d |dw|² <= H(w) <= (d + 6 C²) |dw|², since the row operator has norm at most sqrt(6) C by D4 (its row sums are at most C and its column sums at most 6C); so its kernel is the kernel of dw, the gauge directions. G_X(t) is the sum over the flat orbits of X of (volume of the orbit) (2 pi/t)^(9|X|/2) det(H on the normal space)^(-1/2); the power of t cancels in 2 log G_B - log G_D because |D| = 2 |B|.

**3.3 Where R_0 lies (input E2).** Let delta² be the sum over the faces of X of the squared SU(2) chords; on R_0, delta² = 36 sum_f c_f² <= 216 V tau². The longest side of X is 6P.

- Class b: delta² >= 1/(144 P²) for every field. So **R_0 does not meet a sector of class b** once 216 V tau² < 1/(144 P²), that is tau² < 1/(31104 P^6).
- Class a: if 6 P delta <= 1/2, every link is within 18 P delta of a flat reference connection in the tree gauge. On R_0, 18 P delta <= 265 P³ tau =: eps_0.

**3.4 Class b: statement (b).** By 3.3 every configuration of h_b2 is in R_1. More is true: sum_f c_f² >= A := 1/(36 * 144 P²). The least value of the sum of the clipped terms under this constraint is at least min(d A/4, lam tau sqrt(A/2)), and the second is the smaller for a large bar (one face with chord sqrt(A) is cheaper than many small ones, because the clipped term is linear above tau). By (2.1)

    Z(h_b2) <= (n/576^(4V)) exp( v V + V allowance + V forcedAllowance - (beta/2) lam tau sqrt(A/2) ),      (beta/2) lam tau sqrt(A/2) >= lam sqrt(bhat) m / (408 P).

**3.5 Class a: the Laplace integral on R_0.** Around each flat orbit use the tree gauge coordinates w of E2. Three facts:

- (i) |Q_X(W) - H(w)/2| <= C_0 |w|_max |w|², with C_0 = c (d + C² + C²/sigma) and c absolute. The terms: the second-order part of the curvature, bounded by an absolute constant times |w|_max times the sum of |w_l| over the four links; the difference between chord² and the squared curvature; and the dependence of the transport along a walk on w, at most length times |w|_max, where the sum of |coefficient| times length over the rows is at most C/(e sigma) by D4. **None of these constants depends on P or N**; a walk longer than the torus only repeats links, and its weight is still exp(-sigma length).
- (ii) H(w)/2 >= lambda |w|² on the slice, with lambda = d/(369 |X| (6P)²) from E2 (the Wilson form has this bound) and H >= d |dw|².
- (iii) On R_0, |w|_max <= eps_0 by 3.3.

So on R_0 the integrand lies between exp(-(beta/36)(1 + eps) H/2) and exp(-(beta/36)(1 - eps) H/2) with eps = C_0 eps_0/lambda, up to the factor exp(±v_0) of (2.2) and the Jacobian of the coordinates, 1 + O(eps_0²) per coordinate. The part of the Gaussian outside R_0 has mass at most 6|X| exp(-c d m²), because a Gaussian chord has size bhat^(-1/2) and the threshold is m times that. Hence

    integral over R_0 in the sector  =  (n/576^(4V)) exp(v V) G_X(beta/36) exp(± eps_L),
    eps_L <= v_0 + 9|X| eps + C' |X| eps_0² + 6|X| exp(-c d m²),      9 |X| eps <= C'' (C_0/d) P^13 tau.

**3.6 Class a: the region R_1.** By (2.3) its contribution to Z(h) is at most (n/576^(4V)) exp(v V + V allowance + V forcedAllowance - lam m²/4). The Laplace value of 3.5 is at least (n/576^(4V)) exp(v V - 162 V log beta - C V). The quotient is at most exp(-lam m²/4 + 162 V log beta + C V), which tends to 0 because m² = (log bhat)^(2 log log bhat) grows faster than every power of log bhat, and V <= C^4 (log bar)^(4q).

**3.7 Conclusions.** (a): 3.5 and 3.6 for h_B2 (two tori, the integral is a product) and for h_D; the factors n/576^(4V) and exp(v V) are the same and cancel. (b): 3.4 against the lower bound of 3.6 for h_B2. (c): by (2.1) Z_total <= exp(v V + V allowance + V forcedAllowance), the prior being a probability measure; and Z(h) >= (576^(-3V-1)) exp(v V - 162 V log beta - C V) by 3.5.

## 4. The six places of attack

1. *Configurations with flags inside a sector of class a.* Controlled by (2.3) and 3.6. The price is the remark of the Result: the suppression is exp(-lam m²/4), which beats bar^(-162 P^4) only for a period of polylogarithmic size.
2. *Is inChannels nonnegative although atoms are masked one by one?* Yes, Lemma 1: the bound is made from the atoms that are present, and each of them has all its plaquettes below the threshold.
3. *The loop budget has no factor beta.* It enters as loopCap/beta in eta and as 6 loopCap tau² per site in v_0; loopCap <= 2 m^(1/4) is smaller than every power of the bar. It does change the quadratic form by a relative 2 loopCap/(beta d); that is inside eps_L.
4. *Rows longer than P that wind around the torus.* On the cover they are long walks; their weight exp(-sigma length) is all that the estimates use (3.5 (i)). In a sector they carry the twist, which is how the form of the covering torus arises; no estimate changes.
5. *Is the constant in |S - H/2| <= C |y|_max |y|² independent of P and N?* Yes: C_0 = c (d + C² + C²/sigma). What does depend on P is the lower bound lambda of H in the tree gauge, and this is where the power P^13 comes from.
6. *Does anything at level 0 depend on N outside the class?* The proof uses d, lam, sigma, C of the stage and the four numbers of D5, nothing else. The functions themselves (rows, atoms, activities, and therefore H and G_X) may depend on N; the statements are uniform because the bounds are.

## 5. Not done, and what could still be wrong

- E1 and E2 are inputs. In particular I did not check that the correspondence of 3.1 carries the rows of the cube to rows on the cover with the same budgets when a walk crosses the seams of the component field (I expect it to, since the transport is by group elements and the adjoint action is an isometry that permutes the copies).
- The Laplace step 3.5 is given by its inequalities. The constants C', C'', c and the claim about the Jacobian are standard and not written out. The power 13 is that of my crude lower bound for H; a bound by modes would lower it.
- (a) compares the sector weights with G_X formed from the rows **of level 0 and of the same N**. That 2 log G_B - log G_D equals the Gaussian value of the fine lattice is a different statement, not part of step C.
- Step C concerns the density of level 0 and its own component field. That its sectors are those of the bare field is the statement about the block kernel (YM-R110y, section 1), with the count of changes by the noise.
- Nothing was compiled or computed.

## 6. Comparison with the author's text (added after the verdict was submitted)

Read after the submission: Proposition 6 of `notes/YM-R110x-one-cube.md` (branch `ym/YM-R110x-claude-mac-b-group`, first at `9ce58a92`), and the author's message of about 12:45 UTC.

**Agreement.** The same split into the region without flags and the region with a flag; the same use of Lemma 2 of YM-R110v (class b never without flags; class a within a multiple of P³ times the threshold of a flat connection); the same error, a constant times P^13 monitor/sqrt(bar); the same reason for uniformity in N; the same three conclusions. I checked my two citations of Lemma 2 against its text: "within 18 P delta if 6 P delta <= 1/2" is the case eta <= 1/2 of its proof (D <= 3 Lam delta), and lambda = d/(369 |X| (6P)²) is the constant of the proof of Theorem 3 there. The author uses the general form S_a >= D²/(32 Lam²), which gives 353 P³ in place of my 265 P³.

**Two differences.**

1. *What suppresses a configuration with a flag.* The author: with a flag the gas is a sum over nonempty sets, so |gas| <= exp(V forcedAllowance) - 1 <= 2 V exp(-monitor^(1/5)). I had only |gas| <= exp(forcedAllowance * flags), without the "- 1", and used the clipped term of the large plaquette, exp(-linear monitor²/4). Both hold, and so does their product. Mine is the smaller number and does not use the forced activities; the author's does not use the linear part of the clip. The remark of the Result stays as it is: either way the factor is far from exp(-c bar), and the period must be polylogarithmic.
2. *Statement (b).* The author gets it from the smallness of the flagged part. Section 3.4 here gives the stronger bound exp(-c sqrt(bar) monitor/P), from the fact that the plaquettes of a class-b configuration cannot all be small.

Also: I bound the atoms in absolute value and so do not use their invariance; the author's text cites it but does not need it either.

**The open point E1 of section 5 is closed** by an argument that I checked: a transport is an element of the group; an element outside the identity component permutes the 36 summands of the Lie algebra and acts on each by the adjoint action of an element of SU(2) (the q act as ±1 or as fixed rotations, the same on every copy). So the slot of a walk on the cube is, copy by copy, the slot of the lifted walk on the cover, with the same coefficient and the same length, and the squared norm on the cube is 1/36 of the sum over the copies. A walk that crosses a seam of the component field changes the sheet; nothing else happens.

**Corrections to this note made in the same commit:** (2.1) and (2.3) are bounds for the absolute value of the density, which is a signed function where there are flags.

