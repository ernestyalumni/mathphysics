# YM-GLUE2. Obstructions to volume-uniform gluing criteria at beta = 11949/5000

Worker: `claude-opus56-obstruct` (Claude Opus 5.6), base master 087cfdb1a. Wilson weight exp(beta sum_p tau(U_p)), tau = (1/2) Re tr,
beta_t = beta_s = beta = 11949/5000 = 2.3898. The finite certificate in question is a0e300fbf (YM-N41).

## Result

**Negative.** No worst-case (uniform in the exterior) Dobrushin or Dobrushin-Shlosman sum in the discrete metric holds at this coupling for the
single link, the corner, or the two-corner block, on the space-time lattice or on the terminal slice. The row test of N38g/N38k also fails for
the corner and the two-corner block when lateral links and frames are held fixed. These statements exclude sufficient conditions.
They are not counterexamples to the volume-uniform comparison or to a gap.

"Proof" below means a natural-language proof in this note, unreviewed; "exact" means rational enclosures.

| Criterion | Excluded or open | Reason | Proof status |
|---|---|---|---|
| Single link, arbitrary exterior in Z^4, discrete metric, any positive weights | Excluded: row sum >= 18 rho_0 > 13.8 | One staple flips while the other five cancel | Proof, exact constant. The mechanism is published (section 7) |
| Single link on the terminal slice, frames integrated, **every** ancestor and early pin, any weights | Excluded: every row sum > 2.76 | Four staples of field 4 dominate two temporal mixtures of field at most 2 | Proof, exact constant |
| Corner, exterior in Z^4; terminal slice with supremum over pins | Excluded: sum/links > 5.09; > 2.10 | Theorem 1 with the face count | Proof, exact constants, enumeration by program |
| Two-corner, the same two settings | Excluded: sum/links > 3.62; > 1.25 | The same | The same |
| Corner and two-corner on the slice at one **fixed** pair (ancestor, pin) | Open | Theorem 1 uses a different ancestor for different exterior links | None |
| Cubes with n sites per side: in a slice (2, 3), on Z^4 (2, 3, 4) | Excluded | Theorem 1 | As for the corner |
| Larger cubes: slice n >= 4, Z^4 n >= 5 | Open: the count gives .809 at n = 4 and .860 at n = 5 | A lower bound below one decides nothing | None |
| One whole time slice, frames and neighboring slices in the exterior | Excluded for every spatial size L >= 3: sum/links > 1.44 | Each link has two private temporal neighbors | Proof, exact constant |
| Row diameter of N38g/N38k, corner and two-corner, lateral links and frames fixed | Excluded for every q < 1: diameter > .77 > 2^(-1/2) | The law of one rim link is exp(+-beta <x,U>) | Proof, exact constant |
| The same, frames integrated | Corner: fails (.951(4)). Two-corner: open (largest value .597(12)) | Lateral fields of alternating sign | Numerical |
| Row diameter of a whole slice of n separate pieces | Excluded for large n; the e <= 5/24 test already at n = 8 bridged corners | Affinities multiply | Proof (N38jar Prop. 1 with N38k); published analog |
| Frames as variables, row sum uniform over slices | Excluded: alpha >= .97665 at L = 4, tends to 1 | N38jar Prop. 5, audited | Correct with one rounding error |
| Frames, averaged over the slice law | The argument of Prop. 5 does **not** survive; the variance is O(L^3) | Frames of a slab are independent Haar variables given one adjacent slice | Proof |
| Any averaged single-link variance inequality with constant alpha | alpha >= E[A(beta abs(c))^2] >= u_P^2; numerically .736 | Test function: one link | Inequality: proof. Value: numerical |
| Blocks of frames and slice links inside one layer, uniform exterior | Excluded if the layer has frame order at flat neighbors | Proposition 3 | Reduction: proof. Order: numerical only |
| Such blocks thicker than one layer | Open | No order is expected | None |
| Row-sum inequality (3) of N38jar (ancestor to terminal, no lateral conditioning) | Open | None of the theorems here applies | None |
| s-stride comparison, s fixed, all large beta, all boxes | Excluded | N38jar Prop. 4 at general s: side about 25.6 s at q = 1/2 | Proof |
| s-stride comparison at one beta | Implies m_lat >= log(1/q)/(2s) | Spectral necessity | Proof |

**Hypothesis that fails.** Uniformity over exterior values that nearly cancel the field at a block link. The link is then disordered and one
plaquette of strength beta moves it by a total variation of .771.

**Weakest modifications that escape.** (a) Replace the supremum over exteriors by an average over the actual law. This does not rescue the single
link: the averaged row sum over 18 partners is 3.139(10) (numerical). (b) Use the ancestor-to-terminal influences (3), which condition on no
lateral link. (c) Use blocks whose exterior link count is small against their size, with thickness that grows as beta grows.

## Labels

- Lemmas 1, 2, Theorems 1 to 3, Propositions 1 to 4: **conjectured** in the sense of the README (new natural-language proofs, not reviewed).
- The constants of the `exact` run: exact rational enclosures with the program of this packet, no second implementation.
- `pin`, `layer`, `bulk`, `row`, `row2`, `float`: numerical, double precision. No exclusion labeled "proof" uses them.
- Audit of N38jar Propositions 1 to 5: a review on paper by the same model family as the author of that note.
- Statements about published papers: **source-claims**.

## Evidence

Registration, addenda and outputs: `ledger/evidence/YM-GLUE2/`. Program: `Rust/exact-transfer/examples/ym_glue2_obstruct.rs`
(subcommands `exact geom pin layer bulk float row row2`). Runs 1 to 6 were registered at 9923f2a5d, the program frozen at 159d0e0f5, addendum A at
3cba575e2, addendum B at ca84cc81a.

### 1. One link

With w = (1-t^2)^(1/2) let

    rho_l = int_0^1 sinh(l beta w) sinh(beta t) dt / int_0^1 sinh(l beta w) cosh(beta t) dt,    rho_0 = L_1(beta)/I_1(beta),

and let sigma(a,l) be the same ratio with a beta t in place of beta t (L_1 is the modified Struve function; for l = 0 the first factor is w).

**Lemma 1.** Let V be a unit vector in R^4 and |s| <= l. Then

    int e^{beta<s,U>} sinh(beta |<V,U>|) dU / int e^{beta<s,U>} cosh(beta <V,U>) dU >= rho_l.

The same holds for a positive mixture of such weights.

*Proof.* Write U = tV + wn and s = s_1 V + s'. The average over n gives sinh(beta|s'|w)/(beta|s'|w). The other factors are even in t, so
e^{beta s_1 t} may be replaced by cosh(beta s_1 t). The ratio is the mean of tanh(beta t) on [0,1] for the density g(t) cosh(beta t),
g = w cosh(beta s_1 t) sinhc(beta|s'|w). Since x coth(xw) is nondecreasing in x, sinhc(aw)/sinhc(bw) is nonincreasing in w for a <= b.
Hence g(t)/[w sinhc(l beta w)] is nondecreasing in t, and the mean of the increasing function tanh is at least its value at s_1 = 0, |s'| = l.
A mixture of numerators and denominators keeps the bound. []

Lower ends of the rational enclosures:

| rho_0 | rho_1 | rho_2 | rho_3 | rho_4 | rho_5 | sigma(2,2) |
|---:|---:|---:|---:|---:|---:|---:|
| .771191 | .725339 | .646018 | .578722 | .526494 | .485466 | .923050 |

**Explicit worst case for one block link.** Let the other five staples cancel and let the sixth go from V to -V. The two laws are
proportional to e^{+-beta<V,U>} and their total variation is rho_0 = .7712. In the chordal W_1 metric the coefficient of one link is at least
beta/4 = .5975 (total field near zero, where the mean of U is F/4). That zero residual field maximizes the total variation is supported by a coarse scan only.
Every one-face influence is at most tanh(beta) = .983, because the density ratio lies in an interval of ratio e^{4 beta}. So a uniform bound
exists, and it is too large for a row sum.

**One block face.** With residual fields k_i V_i on its four links and W the product of the V_i with W = +-1,

    Z(+-) proportional to sum_n (n+1)^2 (+-1)^n [I_{n+1}(beta)/beta] prod_i I_{n+1}(k_i)/I_1(k_i),    E tau = d/d beta log Z.

All 20 exterior staples of a face in Z^4 are independent, so k_i takes every value in [0, 5 beta]. In double precision E tau is .4921 without fields,
.7373 and -.2993 at k_i = 5 beta with W = 1 and W = -1, and .6615 and .0608 at k_i = 3 beta. One flipped staple on a link whose other
four cancel, with the other links at 5 beta, moves E tau from .6363 to .1961. That these are the extremes is not proved.

### 2. Blocks

For a block B of links let K(B,k) be the supremum over exteriors that differ at the link k of the transport distance between the two laws on B, for the metric
that counts differing links. The Dobrushin-Shlosman condition is sum_k K(B,k) < |B|. K(B,k) is at least the total variation of the law of any one link of B.

**Lemma 2.** Let k be an exterior link and p_0 a face containing k and a link i of B. Suppose every other face that contains k and a link of B has an exterior
link that lies in no other face touching B. Let l be the number of faces at i, other than p_0, that contain a second link of B or have no such private
link, plus one if exactly one other face remains. Then K(B,k) >= rho_l.

*Proof.* Let A consist of k and one private link of each of the other faces at k. Fix a unit quaternion q with q^2 = -1. Choose the exterior links outside
A in the circle {a + bq} ("even") and those of A in its orthogonal complement ("odd", anticommuting with q). The face p_0 contains
one odd link and every other face touching B contains zero or two. Conjugate all links of B by q. A face with an even number of odd links keeps its
weight and t = tau(U_{p_0}) changes sign. So the law on B is proportional to Psi_+ e^{beta t} with Psi_+ invariant. Replacing the value of k by its negative
gives Psi_- e^{-beta t}, with Psi_- again invariant. Therefore E_+ sgn t = int Psi_+ sinh(beta|t|) / int Psi_+ cosh(beta t), and
-E_- sgn t is the same expression with Psi_-.
Integrate first over U_i. As a function of U_i, Psi_+- is e^{beta<s,U_i>}, where s is the sum of the other staples at i. Two faces share at most one link,
so no other face at i contains k. Each face at i with a private link has a staple that can be given any value in the circle, and two or more
such unit vectors can be chosen with sum zero. So |s| <= l. Lemma 1 bounds both expressions by rho_l, and the total variation is at least half of
E_+ sgn t - E_- sgn t. []

**Terminal slice with integrated frames.** The law of the slice y is proportional to D(x,y) F(y) w(y), with F(y) = int D(y,z) pi(dz). As
functions of one link, D(x,.) and F are positive mixtures of e^{beta<s,.>} with |s| <= 1, so l increases by two. The kernel satisfies D(x^h, y) = D(x,y) and
D(ex, y) = D(x, ey) for signs e on the links. Conjugation by q gives D(x,(qUq^-1, eta)) = D(d_A x, (U, eta)), where d_A
changes the signs on A. Take x equal to the quaternion i on A and 1 elsewhere, and h = j: then x^h = d_A x and the invariance holds. The same choice of
z serves for F. This needs the supremum over pins (or the class of all pi) and a one-step return.

**Theorem 1.** Count for each exterior link the largest rho_l allowed by Lemma 2. With rational lower ends:

| Block | Links | Exterior faces Z^3, Z^4 | Good exterior links Z^3, Z^4 | Sum/links on the slice | Sum/links in Z^4 |
|---|---:|---:|---:|---:|---:|
| Single link | 1 | 4, 6 | 12, 18 | 7.752 | 13.881 |
| Corner | 9 | 21, 39 | 39, 71 | 2.103 | 5.096 |
| Two-corner | 17 | 34, 68 | 44, 102 | 1.256 | 3.627 |
| Slice cube, 3 sites per side | 54 | 72, 180 | 126, 288 | 1.132 | 3.291 |

*All these conditions fail.* The corner on Z^3 sees 18 faces with one block link and 3 with two; the two-corner block sees 24 and 10. The shared link has all four of
its spatial faces inside the two-corner block. The two-corner block is the one with radial directions (e1,e2,e3) and (e1,-e2,-e3).

**Theorem 2 (single link, every pin).** On a slice of side L >= 3 with integrated frames, for every ancestor x and every early pin (period P >= 3), every row sum of the
one-link influence matrix is at least 3 sigma(2,2) > 2.76. Its spectral radius is at least that number, so no positive weights give a row sum below it.

*Proof.* Choose the lateral links so that all four spatial staples at i equal V, and choose one link k_p in each. Changing the signs of the four k_p turns the spatial field from 4V
to -4V. The temporal factor is a positive mixture of e^{beta<s,.>} with |s| <= 2, possibly a different one after the change. For the field 4V + s the component along V is
a >= 2 and the transverse part is at most 2. The mean of sgn<V,U> is increasing in a and decreasing in the transverse part, hence at least sigma(2,2). The total variation is thus at least sigma(2,2),
and the triangle inequality along the four changes gives sum_p C_{i k_p} >= sigma(2,2). The twelve partners split into three such selections. A
nonnegative matrix with all row sums at least r has spectral radius at least r. []

**Theorem 3 (one whole slice).** Let B be all spatial links of one time slice, with temporal links and the neighboring slices in the exterior. Then
sum_k K(B,k) >= 2 rho_1 |B| > 1.44 |B| for every L >= 3.

*Proof.* Set the temporal links to 1. Let the slices above and below be opposite on every link except i. At i let the link below be s and the link above
be +-V, with s orthogonal to V. The law of y is w(y) e^{beta<s+-V, y_i>} up to normalization, and w is gauge invariant. A gauge transformation at one end point of i shows
that y_i is Haar under w. So the law of y_i is proportional to e^{beta<s+-V,.>}, with total variation rho_1. The link above belongs to no other face touching B. The same holds for the link below. []

*Controls.* As beta -> 0, rho_0 = 4 beta/(3 pi) + O(beta^3), so the counts do not exclude small beta. 18 rho_0 = 1 at beta = .131031 and rho_1 = 1/2
at 1.344. The Monte Carlo test of Lemma 2 on the corner (14 exterior links in Z^4, 9 on a slice, 18 of its 46 lines with two or more faces at k) gives
no value below .5664(41), against the smallest bound .4855.

### 3. Row diameter with fixed lateral links

**Proposition 1.** Fix all temporal links to 1, the return slice z, and all links outside B. For B the corner or the two-corner block the
total-variation diameter of the rows x -> law(y_B) is at least rho_0 > .7711.

*Proof.* Consider the block links at the vertex e_1. Every face touching them has either exactly one of them as its only block link, or passes through e_1 along two of them.
The second kind is invariant under a gauge transformation of the block links at e_1. At every such link except one rim link i, choose
z and the lateral staples so that the total field vanishes. This is possible since for a given ancestor link the return link and the lateral staples (none, one or two, each with a private exterior link) are free unit vectors.
At i choose z_i and the lateral staples with sum zero (one lateral staple in the two-corner block, two in the corner), so that only the ancestor field x_i remains.
The gauge transformation shows that the law of y_i is proportional to e^{beta<x_i,.>}. Now compare x_i and -x_i. []

The test of N38g/N38k requires a diameter at most (q/(1+q))^(1/2) < 2^(-1/2) = .7071, and rho_0^2 > 1/2. So this test, uniform in lateral pins, fails for every q < 1.
The comparison itself is not refuted by this configuration: a single link in a fixed column field has maximal correlation of order I_2/I_1 = .492 < .577
(heuristic, not a bound for the block).

With integrated frames (numerical): corner .8009(88) with three links changed and .9510(35) with all nine; two-corner block at most .597(12) in the nine variants tried. The registered
prediction that the two-corner block exceeds .7071 **failed twice**. A small value is a lower bound of a supremum and gives no positive statement.

### 4. Audit of N38jar, Propositions 1 to 5

| Item | Finding |
|---|---|
| Prop. 1 (bridges) | Correct. With the later threshold e <= 5/24 of N38k the test fails at n = 8 bridged corners instead of 5: 1.025749^n > 29/24 |
| Prop. 2 (shared edge) | Correct. A spin-one function of R has heat-kernel eigenvalue e^{-2s}, and K_1 contains two steps, e^{-4s} |
| Prop. 3 (necessary gap) | Correct. (1-x)(x-q) <= 0 at x < 1. Numbers .34657 and .36387 reproduced |
| Prop. 4 (large beta) | Correct. .030104 against .029165 at n = 26, first failing sides 26 (degree two) and 13 (Abelian), periods 28 and 20 reproduced |
| Prop. 5: reflection positivity | Correct for even L. The planes bisect bonds. The maximizer argument needs one with the fewest nonzero bonds, which exists by compactness |
| Prop. 5: condition "slices equal to one" | Legitimate, since the row sum is assumed uniform over the other variables |
| Prop. 5: second variation and sum rule | Correct: each component is at most 1/(2 beta_t sum(1-cos p_i)), and four components give the factor 4 |
| Prop. 5: heat-bath step | Correct. It uses weighted l^1 oscillations of bounded functions and reversibility, not compactness |
| Prop. 5: numbers | 1517/7680 exact; m^2 >= .669384; k <= 18 confirmed (limit 18.107); 1.0110 confirmed |
| Prop. 5: .97666 | **Rounded in the wrong direction.** 1 - 1/(64 m^2) = .9766577, so the bound is alpha >= .97665. No conclusion changes |

### 5. Frames

**Proposition 2 (average over the slices).** Given the spatial links of the slice t, the temporal links of the slab (t,t+1) are independent Haar variables. Hence for functions
f = sum_v s_v^a the variance under the full law is O(L^3), and the infrared argument gives no divergence.

*Proof.* A gauge transformation at the vertices of time t+1 multiplies these links freely and transitively and fixes the slice t. []

The exclusion of Proposition 5 therefore concerns uniformity over the pair of adjacent slices. The slab links are not independent given both slices. What remains after averaging
is local. If sum_i E Var_i f >= (1-alpha) Var f for all f, then f = U_i gives

    alpha >= E |E(U_i | rest)|^2 = E [A(beta|c|)^2] >= u_P^2,    A = I_2/I_1,  c the staple sum,  u_P the mean plaquette.

*Proof.* The Haar marginal of U_i gives total variance one, the other links contribute zero, and u_P = E[A |c|]/6 <= E A. [] On 8^4 the middle term is .7360 and u_P = .6276 (numerical). The registered
prediction .70 +- .03 was missed. So a single-link constant at most .577 is excluded numerically, and alpha < 1 is not.

**Proposition 3 (blocks with frames and slice links).** Let mu_L be the law of the frames phi of one slab and the links y of one slice, with the neighboring slices equal to one and the other frames equal to one:

    exp( beta sum_e [ <1,y_e> + <phi_v y_e phi_w^{-1}, 1> ] + beta sum_p tau(y_p) ).

If a block criterion with blocks of bounded size inside the layer holds uniformly in the exterior, then E|sum_v phi_v|^2 <= C L^3. It is therefore excluded if E|L^-3 sum phi_v|^2 stays bounded below.

*Proof.* The blocks have the same conditional laws under mu_L, so the criterion gives Var f <= C' sum_B E Var_B f with C' independent of L. The right side is O(L^3) for f = sum_v phi_v^a. The mean of f is zero under
phi_v -> phi_v h. []

| L | 4 | 6 | 8 | 12 |
|---|---:|---:|---:|---:|
| E\|L^-3 sum phi\|^2, start flat | .5014(10) | .4629(5) | .4409(6) | .4214(12) |
| L^3 times this value | 32.1 | 100.0 | 225.7 | 728.1 |

By the registered rule this is order, with agreement of flat and random starts. It is not a proof: reflection positivity is lost for the covariance after the slice links are integrated. The exclusion of blocks inside one layer is
thus **numerical**. By counting alone, layer boxes with 2 to 6 sites per side are excluded (sum/links 3.74 to 1.57), and the infinite layer is not (.850). The frame phi is not a
gauge-invariant observable of the slice, so this is not a physical order. Thicker blocks remove the conditioning on flat neighbors.

### 6. Stride

**Proposition 4.** Let the comparison at stride s hold with constant q < 1 for all periods and terminal times on a finite graph. Then

    m_lat = -log(lambda_1/lambda_0) >= log(1/q)/(2s).

For fixed s it fails on the open box with n sites per side for all sufficiently large beta if

    4(1 - cos(pi/n)) < 2 cosh( log(1/q)/(4s) ) - 2,

that is, for q = 1/2, from n = 26, 52, 103 at s = 1, 2, 4, and asymptotically n > 4 sqrt2 pi s/log(1/q) = 25.6 s.

*Proof.* The first part is N38jar Prop. 3 with K_1 replaced by its s-step form: on an eigenvalue x of the 2s-th power of the normalized transfer matrix, (1-x)(x-q) <= 0. In the Gaussian limit of Prop. 4 the lowest physical functions have
degree two and gap 2w with 2 cosh w - 2 equal to the least curl eigenvalue. []

| (beta, s) at q = 1/2 | Needed m_lat | Status |
|---|---:|---|
| 2.3898, s = 1 | .3466 | Compatible with simulations: m_lat near 1.0, from a sqrt(sigma) = .2660(21) at 2.4 (source-claims, as quoted in YM-N27) and m/sqrt(sigma) near 3.7 (from memory, unverified) |
| 2.5, s = 1 | .3466 | Compatible, m_lat near .70, same sources |
| near 2.7 to 2.8, s = 1 | .3466 | Compatibility ends here by log-linear or asymptotic extrapolation (estimate) |
| beta -> infinity, s fixed | log(1/q)/(2s) | False on boxes of side about 25.6 s; in infinite volume incompatible with a finite physical mass |
| beta -> infinity, s a = ell fixed | m_phys >= log(1/q)/(2 ell) | Not excluded. This is a gap statement with a definite constant, and the box of side 25.6 ell is no longer at weak coupling unless ell is small in physical units |

No rigorous volume-uniform lower bound of m_lat at 2.3898 is known in this program, so no entry is known to hold. A certificate at stride one and one beta is a statement at one lattice spacing. Only s proportional to 1/a(beta) can survive the limit.

### 7. Published overlap

- **Mihajlovic, arXiv:2611.11534v1.** His coupling is the same as beta here, so .3559 is 6.7 times smaller than 2.3898. Theorem 20.4 bounds the functional of his own banded three-link route and does not bound the true influence (his Remark 20.5). The relevant
  statement is Theorem 20.6: at *zero residual field* the forest-gauge plaquette count fails from .36659. That is the mechanism of section 1 for W_1. The same expression at beta is 8.91. Theorem PB.6 is the
  product mechanism of the whole-slice row diameter. His section 10 shows that weights do not rescue forest-gauge single links. **The mechanism and the single-link and plaquette cases are his; not found there:** corner and two-corner blocks, Theorem 2, Theorem 3, Proposition 1.
- **Cohen** (summary page read only): exact single-link threshold beta < .1310308. My root .13103077 agrees, so the single-link total-variation row is not new.
- **Minier, Zenodo 24372848, Sec. III.** The withdrawal is neither an instance of question 1 nor of question 2. Two reasons are given: a representation factor was omitted (corrected norm 4.32628550 at 9/4, reproduced), and upper bounds on matrix entries
  allow the off-diagonal entries to vanish (.084086 against a claimed .034353, reproduced). It is of the type of N38jar Prop. 2: data of the pieces do not determine the glued spectral ratio.

## Not done / not checked

- The combinatorial claims in the proof of Proposition 1 (which faces meet e_1, and private links there) were checked by hand only.
- No second implementation of the exact constants or of the face count. The proofs have had no reader.
- Weights for the block conditions of Theorem 1, and other metrics for blocks, are not treated.
- The slice statements for corner and two-corner take a supremum over ancestors and pins. A fixed pin is open.
- Frame order in the layer is not proved. Row diameters with integrated frames are Monte Carlo values, and that of the two-corner block is undecided.
- Zero residual field as the maximizer for one link, and the face values of section 1 as extremes, are not proved.
- Nothing here bears on the validity of the two-corner certificate a0e300fbf itself.

## Questions for the strategist

1. Should a gluing estimate be allowed any lateral conditioning? Sections 2 and 3 suggest the ancestor influences (3) as the only listed criterion without it.
2. Is a stride-one result still useful, given Proposition 4?

## Resume here

1. Independent review of Lemma 2 and Theorem 2. The weakest step is the slice form of Lemma 2 (invariance of D(x,.) at the special ancestor).
2. Decide the corner and two-corner sums at one fixed ancestor and pin, starting from the domination argument of Theorem 2.
3. Prove or refute frame order for mu_L, first at beta_s = 0, where the slice links can be integrated one by one.
