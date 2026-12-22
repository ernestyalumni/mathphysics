# YM-N38jar-opus. Audit of the paper proof of N38ja, and what a corner constant gives on a larger graph

Reviewer: `claude-opus55-n38ja-rev` (Claude Opus 5.5), December 21, 2026. The author is a Codex session. Reviewed
revision: YM-N38ja at 972eb64e1, with the parts of N38g, N38h, N38e, N38j and N39d that it uses. I read N38ja,
which quotes the outcome of the independent replay, at the start. I opened the verdict file only after my first run of the checks.

## Result

**Verdict: ACCEPT.** On the open three-face SU(2) corner at beta_t = beta_s = 11949/5000, the positive cover implies
e < .124799, a row diameter of at most .57069, and the N35 comparison at one elementary time step for every
q >= .4829910. No mathematical error was found. One change of text is required: the Result, Labels and "Not done"
sections of N38ja still say that no Stage B data exist and that the sign is unresolved.

The proof needs less than it states. The kernel floor of N38d is not needed, and e <= 1/8 alone gives q = 16/33.

**Gluing.** The corner constant does not extend to a connected graph by itself.

- It extends with no loss when the corners are joined by bridges (Proposition 1).
- When two corners share an edge, no inference from the corner constant alone is possible (Proposition 2).
- The smallest sufficient addition I can state is the row-sum inequality (3) below. The certified constant .57069
  leaves .0000036 for all neighbors at q = .483, .00666 at q = 1/2, and .13642 for q -> 1. One neighbor on one edge
  already contributes at least .0202 (numerical), and the 24 exterior incidences of a cubic-lattice corner contribute .277 in
  the model computed here. So q = .483 is not sufficient. A row constant of .300 (e <= .0515) would be, in that model.
- With all temporal frames kept as variables, as in N40, no weights give an admissible influence bound at stride one.
  On the periodic lattice of side four the weighted row sum is at least .97666, against the required .57735
  (Proposition 5).
- No fixed q < 1 at stride one holds for all large beta on all boxes. For q = 1/2 a box with 26 sites per side is a
  counterexample at all sufficiently large beta (Proposition 4). At the single
  coupling 2.3898 I found no counterexample to the volume-uniform comparison. It would imply a lattice gap of
  at least .3639 uniformly in the volume (Proposition 3), which is an open statement.

## Labels

- The theorem of N38ja: **conjectured** in the sense of the plan's README, since it is a new natural-language proof.
  This note supplies the cross-family review of the proof. The cover arithmetic was replayed by another family before.
- "Exact" below: recomputed in integer or rational arithmetic by the program of this review.
- "Numerical": double precision or Monte Carlo, without directed rounding. In the audit this applies to the Gram matrix, the
  spin tail and the mean bound, where I reproduced directed values of N38h and N39d and did not replace them.
- Propositions 1 to 5 and inequality (3): **conjectured**, not reviewed.

## Evidence

Registration, outputs and commands are in `ledger/evidence/YM-N38jar-opus/`. The programs are
`Rust/exact-transfer/examples/ym_n38jar_opus_audit.rs` and `ym_n38jar_opus_gluing.rs`. Each run was registered first
(a25799a5c, 9bec677e7, 695873dd2), except gluing run 3, which repeats run 1 with one more printed line. Audit run 1
reported one failure. It came from my check, which compared two different valid tail bounds. The corrected runs 2 and 3
pass all lines.

### 1. The proof, step by step

Notation of N38g: D is the normalized electric kernel, lambda has density prod_i exp(beta_s tau(q_i))/Z(beta_s)^3 with
respect to Haar on the three chords, mu(x) is the mean of D(x,.) under lambda, and e is the supremum of
Var_lambda D(x,.)/mu(x)^2. The truncated mean and variance over the 47 states are u and V, and d = .007116.

| Step | Finding |
|---|---|
| The 47 features represent the truncated kernel | Exact. Each feature is homogeneous and harmonic in each chord, invariant under common conjugation, and an eigenvector of the three radial Casimirs with the stated labels. Distinct features are orthogonal and the Haar norms are those in the table. The admissible labelings with twice-spins at most two are exactly these 47. This characterizes the basis without using its strand construction |
| Link eigenvalues, C_i with one factor per radial link and two per rim link | Verified |
| 349 invariant terms | Exact: the dictionary expands to the 1838 Cartesian coefficients |
| Gram matrix | All 1128 entries recomputed at density exp(beta tau)/Z, that is with **two** magnetic half-weights, as N38g requires. Agreement 1.3 x 10^-15 |
| Omitted spins | The L2(lambda) norm of the remainder bounds both the error of the mean and the error of the standard deviation. My value of the bound is .0070077, below the registered .0071153 < d |
| P = (u - 4d)^2 - 8V, coefficients (2 - delta_ij)(h_i h_j - 8 c_i c_j Sigma_ij) | Verified, with h_0 = 1 - 4d |
| Invariant coordinates | Verified, see below |
| Stationary point of a^p (1-a^2)^(q/2) | Verified: a^2 = p/(p+q), and the squared maximum is (p/(p+q))^p (q/(p+q))^q. The square is unimodal on [0,1], so the minimum on an interval is at an end point |
| Cover | Not repeated. The 470 recorded leaves form a complete prefix-free partition of both charts (224 and 246), all recorded lower bounds are positive, and none exceeds P at the center of its box |
| Sign implies e <= E | Verified, exact |
| E, v, q | Exact: E = 155998076626561/1250000000000000, v(E) <= 57069/100000, v^2/(1-v^2) = 3256870761/6743129239 = .4829910 |
| e gives v, and v gives q | Verified again from N38g: the row is D(x,.) F lambda / a_x with F a mixture of normalized rows |

**Domain.** A triple of unit quaternions gives a_i, r_i = (1-a_i^2)^(1/2) and unit vectors n_i, arbitrary when r_i = 0. The
matrix B of the dots b_ij is positive semidefinite, and the triple product is s r_1 r_2 r_3 D(b)^(1/2) with s = +1 or -1.
So every configuration has at least one preimage in the closed box [-1,1]^6 with D(b) >= 0, in one of the two charts. Only
this direction is needed for a lower bound. No division occurs, and at r_i = 0 or D(b) = 0 the monomials are continuous.
The cover has no exterior leaf, so its validity does not depend on the rule for discarding boxes. In a box where D(b)
changes sign, replacing its range by the intersection with [0,1] keeps all physical points. I compared P in the
Cartesian and in the invariant variables at 20000 configurations on both charts, degenerate ones included. The largest
difference is 4 x 10^-10.

**The floor of N38d can be dropped.** On the cover P > 0, so (u-4d)^2 > 8V >= 0 and u - 4d has no zero. It is
continuous on the connected space SU(2)^3, and its Haar mean is 1 - 4d > 0, because the nonconstant features have mean
zero. Hence u - 4d > 0 everywhere. The value .307147677 is then not a premise. Another family reproduced it numerically, but
the paper argument behind it has had only a same-family recheck (YM-N37N38r).

**From the sign to e.** With sqrt(8V) < u - 4d, mu >= u - d and sigma <= sqrt V + d,

    mu - sqrt 8 sigma > (3 - sqrt 8) d > .17 d.

This already gives e <= 1/8, v <= 4/7 and q = 16/33 = .48485. The mean bound mu < 3/2, read from N38h, only improves
.48485 to .48299. I reproduced that bound without its tail to 10^-12.

**Direct test of the represented quantity.** A Monte Carlo evaluation of e from the definition of the Wilson kernel, with the
site frames sampled and no spin expansion, agrees with the 47-state value at 21 rows within the registered tolerance. At the
flat row it gives .0274(5) against .02764.

**"All pins" and "stride one".** N35 fixes one slice configuration b. N38g bounds the row for every return profile
F(y) = integral D(y,z) pi(dz) with pi a positive finite measure, a class that contains every b and every length of the
return arc. N38ja uses the same class. "Stride one" is one elementary time step in N38g, N38h and N38ja. It is **not** the
fixed physical stride of R552bp. The terminal time satisfies 2 <= t <= P-1 in elementary steps. If t = 2, the second ancestor is the pin
and K_2 is the projection on constants, which the proof allows.

**The certificate is far from sharp.** The numerical supremum of V/u^2 is .02764, at the flat row. With the tail charged, e is about
.0296 and v about .210, against the certified .1248 and .57069.

### 2. Gluing

Write K_1(G) for the pinned operator on a spatial graph G. A sufficient condition for the comparison is

    || K_1(G) on centered functions || <= q/(1+q),                                              (1)

that is, a maximal correlation of at most (q/(1+q))^(1/2): .57735 at q = 1/2 and 1/sqrt 2 in the limit q -> 1.

**Proposition 1 (bridges).** Let G consist of any number of corners joined by bridge edges. Then (1) holds on G with the constant of
one corner, for all pins.

*Proof.* A spin network has spin zero on a bridge, because one side would otherwise be an invariant tensor with a single open
index. So the physical functions are generated by products of corner functions, and the electric kernel, the magnetic weight
and the pinned law factorize. K_1 is a tensor product, and its centered norm is the largest centered norm of a factor.

On these graphs e is not bounded: at the row that is flat on n corners, 1 + e_n >= (1 + e_1)^n, and the interval for this row in
N38h gives e_1 >= .025749, so e_5 >= .1355 > 1/8. **The test e <= 1/8 thus fails on five corners where its conclusion is
true.** It cannot be the quantity that is propagated to large volume.

**Proposition 2 (shared edge).** For two corners sharing an edge there is a strictly positive, reversible, positive semidefinite
family of kernels for which every pinned law of the separate corner observables equals the product of the two isolated Wilson corner
laws. For every q < 1 the comparison fails for some member of the family at long times.

*Proof.* After fixing the common edge, a physical configuration is a pair of chord triples modulo one common rotation. Almost everywhere
it is (orbit of A, orbit of B, relative rotation R in SO(3)), and the reference law is a product with Haar in R. Take the tensor product
of the two corner kernels with the heat kernel on SO(3) at time s. The corner observables evolve as in the Wilson corners. On the
spin-one functions of R the stationary K_1 has the eigenvalue exp(-4s), which exceeds q for small s. These kernels are not Wilson
kernels. They show that the corner constant does not determine the constant of the glued graph.

This is the quantitative form of the six-link obstruction in N40, whose residual character is a function of R. The missing input
must control the relative frame of adjacent corners.

**Proposition 3 (a necessary condition).** If the comparison with constant q holds on G for all periods and terminal times, then the transfer
matrix of G satisfies -log(lambda_1/lambda_0) >= (1/2) log(1/q): .34657 at q = 1/2 and .36387 at q = .483.

*Proof.* Let the period and both arcs tend to infinity. The pinned law converges to the stationary law, and K_j tends to the 2j-th power
of the normalized transfer matrix. On an eigenvalue x < 1 of K_1 the comparison reads (1-x)(x-q) <= 0, so x <= q.

A volume-uniform comparison at stride one is therefore at least a volume-uniform lattice gap at this coupling.

**Proposition 4 (no constant uniform in beta).** On the open box with 26 sites per side, for q = 1/2 or q = .483, the stride-one comparison fails
for all sufficiently large beta_t = beta_s, at the flat pin and a suitable period.

*Proof.* The box is simply connected, so the only minimum of the action given the flat pin is the flat history, up to gauge and a constant
temporal twist that the pin absorbs. By Laplace's method the scaled path law converges to independent Gaussian bridges, three colors for each
eigenvalue l of the curl operator, with 2 cosh w - 2 = l. Constant rotations are integrated at each slab, so the lowest physical
functions are color singlets of degree two. Their stationary K_1 eigenvalue is exp(-4w). The comparison requires
l >= q^(1/4) + q^(-1/4) - 2 = .030104 at q = 1/2 and .033192 at q = .483. The least eigenvalue on a box with n sites per side is
4(1 - cos(pi/n)), which is .029165 at n = 26. For another q < 1 the same proof applies once n is large enough. Truncating the test function to a bounded one preserves the strict violation. In
the Gaussian limit at n = 26 the first violations with the terminal in the middle of the period occur at period 28 for q = 1/2 and period 20 for q = .483.

The corner has least curl eigenvalue 2 and exp(-4w) = .0052 in the same limit. The corner value therefore carries no information about the
box. For the Abelian group R the linear modes are physical, and the comparison already fails at 13 sites per side.

**Proposition 5 (frames as variables).** Let the influence matrix of the lifted stride-one law on the periodic lattice of side L (even) be
bounded in total variation, uniformly over the other variables, with weighted row sums at most alpha for some positive weights. Then

    alpha >= 1 - 1/(L^3 m^2),   m^2 >= 1 - (4/beta_t) L^(-3) sum_{p != 0} 1/(2 sum_i (1 - cos p_i)).            (2)

*Proof.* Condition on two adjacent slices equal to one. The temporal links between them then have density
exp(beta_t sum tau(g_v g_w^-1)), a model of unit four-vectors s_v with nearest-neighbor coupling beta_t. Let Z(h) be its partition function
with s_v - s_w replaced by s_v - s_w - h_vw in the quadratic form of the exponent. Writing each Gaussian factor across a reflection plane as a
Fourier integral, the Cauchy-Schwarz inequality gives Z(h)^2 <= Z(h')Z(h''), where h' and h'' are the two reflected fields with h = 0 on the cut.
A maximizer with the fewest nonzero bonds is therefore h = 0. The second variation at h = 0 bounds each component of the Fourier
transform by 1/(2 beta_t sum(1 - cos p_i)) for p != 0. The sum rule for |s_v| = 1 gives the bound on m^2, the mean of |L^-3 sum s_v|^2.
A row bound alpha contracts the weighted oscillation under the heat bath, so sum_v E Var_v(f) >= (1 - alpha) Var(f). For
f = sum_v s_v^a, summed over the four components, this reads 1 >= (1 - alpha) L^3 m^2.

For L = 4 the sum in (2) is 1517/7680, m^2 >= .66938 at beta_t = 2.3898, and **alpha >= .97666**. The required value is .57735. For
blocks of at most k frames, with slice links kept in other blocks, the same proof gives alpha >= 1 - k/(L^3 m^2). At L = 4 this excludes all such
blocks with k <= 18. For L -> infinity the bound tends to one for every k when beta_t > 1.0110, since the lattice sum tends to .252731. The method
of N40 therefore needs a larger stride, or frames that are averaged over the slices and not fixed uniformly. This excludes a method. The order of
the frames is not a physical long-range order, since constant rotations that fix a flat slice act trivially on its observables.

**The row-sum inequality.** Represent the slice by its corner chords, modulo the residual gauge group. Change the ancestor in corner c' only, couple the two
terminal laws, and let H_cc' bound the probability that the chords of corner c differ, for the same coupling at all c. As in N40, section 4, the oscillation
argument gives (1) if, in both time directions and for every corner c,

    R_c + sum_{c' != c} H_cc' <= (q/(1+q))^(1/2),                                                (3)

where R_c = H_cc is the row diameter of corner c in the presence of its neighbors. This is the additional inequality. It is sufficient and not
necessary. The total variation between the two laws of the chords of c alone is a lower bound for H_cc', so computed marginal influences test (3) from
below. They do not prove it. Two points separate R_c from the constant that N38ja certifies.

1. The neighbors change the weight of the shared links. In the two-corner graph of N40, with the common link fixed to one and r the product of the frames
   across it, the second corner enters only through a response W(r). For central ancestors W is a class function, and the link
   eigenvalue a_1 = .4921 becomes .5525 when the second corner is flat and .4234 when its three faces are -1.
2. The frame at one end of the shared edge is no longer averaged. At 16 structured rows the open-frame analog of e reaches .035(1), at rows such as
   (i,-i,1), above the closed supremum .0276. N38ja does not cover it.

Numerical values (total variation, lower bounds over 20 ancestors and five return profiles in the class of N38g):

| Quantity | Value |
|---|---:|
| Row distance on the isolated corner | .130 |
| H for one neighbor on one radial edge | .0202 |
| Row distance when both corners change | .140 |
| Lattice corner with 24 exterior plaquettes: influence of one at a radial link, at a rim link | .0150, .0104 |
| The same, sum over the 24 plaquettes | .277 |
| The same, all 24 plaquettes changed together | .091 |
| The same, row distance when everything changes | .220 |

The exterior is modeled by independent attached plaquettes, two on each radial link and three on each rim link, as in the cubic lattice. This counts
incidences. The lattice has 21 distinct exterior faces, because the three other faces of the cube each contain two rim links, and exterior faces share edges with
each other.

| Target q | Right side of (3) | Left for neighbors after .57069 | One neighbor / budget | 24 plaquettes / budget |
|---|---:|---:|---:|---:|
| .483 | .5706936 | .0000036 | 5600 | 77000 |
| 1/2 | .57735 | .00666 | 3.0 | 42 |
| q -> 1 | .70711 | .13642 | .15 | 2.0 |

The value q = .483 is exactly what one isolated corner needs, so nothing remains for a second one. At q = 1/2 the sum over 24 plaquettes would fit if R_c <= .300,
which corresponds to e <= .0515. The numerical row values (.21 closed, .235 open from e = .035) meet this. **At this coupling the obstacle is the loose certificate and
the missing treatment of the frames, not the size of the true influences.**

**The R552bi form.** For patches of side 2^m a root-to-leaf path has m splits in time and 3m in space. With angles rho_t and rho_s, the gate of R552bg
can be met for some m only if (1-rho_t)(1-rho_s)^3 > 1/4. With rho_t = .57069 this requires rho_s < .16493. Even at rho_s = 0 the first side
that passes is 2^13. If all angles are equal, the condition is rho < .29289, which .57069 misses by a factor 1.95. The time angle would moreover be needed with
pinned lateral faces, which N38ja does not treat.

### 3. Changes

Required:

1. N38ja: rewrite the Result, Labels, "Not done" and "Resume here" sections, which predate the acquisition and contradict the last two sections.

Suggested:

2. N38ja: remove the N38d floor from the premises, using the connectedness argument above.
3. N38ja: say that e <= 1/8 already gives q = 16/33, and that the N38h mean bound only yields the last improvement to .483.
4. N38ja: state the ranges 2 <= t <= P-1 and that the stride is one elementary step, not a physical stride.

## Not done / not checked

- The interval arithmetic of the cover was not repeated. I read the source of the evaluator and checked the partition.
- The numerical part of section 2 gives lower bounds for suprema in double precision. None is a certificate. The response of the second corner is truncated at
  twice-spin two. The total influence on a lattice corner is computed in a model with independent exterior plaquettes.
- (3) was not proved for any graph with a shared edge. The return arc introduces a second set of interface frames that has to be charged as well.
- Proposition 5 does not exclude blocks that contain both frames and slice links, nor a comparison that averages over the slices.
- No value of beta is given in Proposition 4. No statement is made about the volume-uniform comparison at beta = 2.3898 itself.
- The infrared bound and the Gaussian-domination argument are standard. I wrote out the proof and did not open a source.
- The N38b supremum bound for features was used as reviewed in YM-N40-opus-review.

## Questions for the strategist

Is a stride-one statement at one bare coupling still wanted? R552bp needs a fixed physical stride, and Proposition 4 shows that no stride-one constant survives
beta -> infinity. The corner is useful as a test of methods, and not as an input to that estimate.

## Resume here

1. Certify e <= 1/20 on the closed corner: replace 8 by 20 and 4d by 6d in P. The numerical margin is large (.030 against .050), and v(1/20) = .2939.
2. Extend the certificate to the open-frame kernel, with an arbitrary response in the cone of functions W(r) produced by neighbors. Together with
   a bound on the response this would prove (3) for two corners sharing an edge, and then for trees of corners.
3. For the cubic lattice, first find a treatment of the frames that does not condition on flat slices. Without it, (2) stops the argument at stride one.
