# YM-GLUE11. Review of YM-GLUE6h and YM-GLUE6j, and whether either criterion can hold at some cell size

> **Review notice, December 24, 2026.** YM-GLUE11r (`claude-mac-b`, commit `6cdf4c78`, same model family) read the simulation program and found no error; a second program with its own lattice and sampler reproduces sixteen of the numbers below within 1.3 combined standard errors; section 2.4 (i), (ii) was rederived.
> Two corrections, both to the periodic form of section 2.2 and both made there: the six-point rule is 9 to 10 percent low at h = 4, and the lateral period 8 flattens the decay at h = 5 and 6. The verdict is unchanged.

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Packet YM-GLUE11, branch `ym/YM-GLUE11-claude-mac-criteria-review` from `87b579ab3`.
Objects: YM-GLUE6h at `cd9215d3c` and YM-GLUE6j at `49c0cffc9`, both by a Codex session. The reviewer belongs to another model family than the author.
SU(2) Wilson action, weight exp(beta sum_p w_p), w_p the half trace of the plaquette, beta = 11949/5000 = 2.3898 where a number is needed.

## Result

**Part 1 (review).** Both notes are correct as stated. I accept every theorem of YM-GLUE6h and of YM-GLUE6j and ask for no change to a statement; three precisions are listed in section 1.6.
All constants were rederived by hand and then recomputed by a program written from the statements (`ledger/evidence/YM-GLUE11/review_checks.rs`).
Neither note claims that its hypothesis holds at beta = 2.3898.

**Part 2 (can either criterion hold at some cell size).** Not at a size at which anything can be checked. In one sentence: **neither criterion can serve as a certificate, because the tested quantity carries the surface of the cell as a factor and therefore falls below its threshold only at cells of about ten lattice spacings (uniform test) or more than four (moment test), where the tested box has thousands to millions of links and the test is still a worst case over boundary values.**

1. **Uniform test of YM-GLUE6h, measured at 2.3898.** On a reachable mask (the slab) and for one explicit quadruple of pins the log cross ratio is 2.93 at s = 2, 2.23 at s = 3 and 1.84 to 2.15 at s = 4, each computed twice by independent runs. The criterion needs less than .0738. Per site of the source the value falls by the factors 4.4 and 2.8, and the surface of the source grows like s^3. Under the assumption most favorable to the criterion the value stays above the threshold up to s = 9 (extrapolated; the same with the corrected decay factor of YM-GLUE11r). Section 2.2.
2. **Moment test of YM-GLUE6j, measured at 2.3898.** On the mask without pinned cells the cost q is at least .092, .039 and .018 at s = 2, 3, 4. The criterion needs less than 1/79 = .0127. At s = 5 the bound is .006 and decides nothing. Section 2.3.
3. **The variant YM-GLUE6v is not refuted by these measurements.** With its worst case over exteriors in place of separator inputs the same bound is .0087 at s = 2 and .0076 at s = 3, below 1/79. It is not shown to hold either, and for most masks its kernel is an integral over more than a thousand links. Section 2.3.
4. **Large beta.** A wall of signs with flux -1 through every plaquette leaves the hidden links an SO(3) symmetry, and no maximizer of the action is invariant under it (a short paper proof, no second reader). At large beta the layer next to such a wall should then order, and the uniform test fail at every cell size (an argument, not a proof). Measured with four free layers: order at beta = 6, none at beta = 3, the onset near 4. Section 2.4.
5. **The same wall at 2.3898 (the candidate of the packet): no order (measured).** The correlation length of the order parameter is a fraction of a site. So the uniform test is not killed at the benchmark by this wall; the supremum over all walls is not decided. Section 2.4.
6. **Rare pins.** Walls that order the layer are far too improbable to break the moment condition (8) (orders of magnitude, section 2.5). What (8) does not average is the worst case over separator inputs.
7. **Part 3 was not done**, by the rule of the packet. Section 2.7 lists what a criterion needs in order to be true in a theory with a gap and checkable; its last item is the practical one: measure the tested quantity of a proposed criterion at s = 2, 3, 4 before proving more about it. That takes minutes.

## Labels

| Statement | Label |
|---|---|
| The implications of YM-GLUE6h (its (4), (5), (7), (8)) and of YM-GLUE6j (its (4) to (9), (1)) | paper proofs, **accepted** here by a reader of another model family by rederivation; **conjectured** by the rule of the program for paper proofs |
| The count matrix, M w, the initial counts, the arithmetic of (8), the separation claims on the lattices listed in section 1.4 | **reproduced** by `review_checks.rs` (integer enumeration, exact rationals) |
| Inequalities (4) and (5) of YM-GLUE6j on random finite channels | **reproduced** numerically (double precision); the proof is the paper argument |
| The transfer matrix of the Wilson action is positive with a simple vacuum (used by both notes through YM-GLUE6, section 3) | **source-claims**; not rederived here |
| Section 1.7, behavior of both tests for a massless Gaussian field | paper derivation in a model, **conjectured**, no second reader |
| The identity of section 2.1 and the lower bounds for q and for the cost of YM-GLUE6v in section 2.3 | paper derivations, **conjectured**, no second reader |
| All numbers of sections 2.2, 2.3 and 2.4 (iv) | **measured**: Monte Carlo, one program, registered before it was written, no second reader of the program; statistical errors only |
| The statements "fails at s = 2, 3, 4" | **measured** lower bounds for a supremum, by the registered rules U and M; not proofs |
| "Cannot hold before s = 10" | **extrapolated** from the measured decay under a stated assumption; unchanged with the corrected decay factor of YM-GLUE11r |
| Section 2.4 (i), (ii) | paper proofs, **conjectured**, no second reader |
| Section 2.4 (iii), order at large beta and failure of the uniform test at every s | an argument; **not proved** |
| Section 2.5 | estimates of orders of magnitude |
| The string tension used in the caveat of section 2.2 | **source-claims**, taken from YM-O04 |

Nobody has a proof of a mass gap for this theory at any coupling outside the strong-coupling region. Nothing below is such a proof.

## Part 1. Review

### 1.1 What was done

I read both notes at their pins line by line and rederived each displayed formula before reading the proof given for it. I then wrote one program from the statements, not from any earlier audit, to recompute what is finite.
The earlier audits by Codex sessions (YM-GLUE6hi, YM-GLUE6ki and the paper reviews named on the tracker) were not opened before the verdicts below were fixed.

### 1.2 YM-GLUE6h

Notation of the note: source cell C with values x, x'; box B of the 3^4 cells around C; N the free cells of B; separator Sigma, the links of N anchored on the outermost site layer of B, with values y; I the other links of N; z the pinned cells of B other than C; R the free cells outside B.

| Item | What was checked | Verdict |
|---|---|---|
| Section 1, separation | The three anchors of a plaquette lie within maximum distance one. A site of B off the outermost layer is at distance at least two from every site outside B. A site of C is at distance at least s from the outermost layer. So no plaquette meets C and Sigma, C and R, or I and R, and every plaquette that meets I has its anchors in B, whatever cells are pinned. | accept |
| (1), (3) | After the integration over I the density of (y, R) given the pins is K_z(x,y) W(y,R), with W free of x. The terms that see x and not I depend on (x, z) only and are constants. | accept |
| Section 2, variation bound | A density ratio with values in [u, v], mean one and v/u <= e^Delta has variation distance at most (v-1)(1-u)/(v-u), with maximum (e^(Delta/2)-1)/(e^(Delta/2)+1) = tanh(Delta/4) at u = e^(-Delta/2). | accept |
| (4) | E[f \| x] is the integral of g(y) = E[f \| y] against the law of y, and g does not depend on x. The change of y is made one cell of N at a time with all other cells of B pinned; each step is a source change in that cell with the pinned set P union N. Every cell of N carries separator links, so the sum over cells is complete. | accept |
| Section 3, masks | After a call with source C_k the pinned set is P_0 union B(C_0) ... union B(C_k). A child C_k + e of a source reached by the step d lies outside the box of the parent exactly when d + e has a coordinate of absolute value two. | accept |
| Section 3, counts | M, M w = (530, 872, 1092, 1233) <= 55 w for w = (10, 16, 20, 23), initial sum 1472 < 3 x 550. | accept; reproduced |
| (5) | Induction on the lower bound d of the distance to the test. At d = 1 the trivial bound osc f and w_i >= 10. For d >= 2 every child is at distance at least d - 1 and has the whole box of its parent pinned, so the row of M applies. | accept |
| (6), (7) | Band of M_s cells changed one at a time; covariance bound osc(f) osc(E[f \| band])/4; time period to infinity at fixed spatial torus and fixed t, then t to infinity. With a positive transfer matrix and a simple vacuum the spectral measure of every invariant spatial test has no mass above lambda^(1/s). | accept, given the source claim on the transfer matrix |
| Section 4, scales | The remarks on a bound A s^k exp(-mu a s) are elementary and correct. | accept |
| (8) | Affine interpolation of the action in the source; one changed partner moves the field of a link by at most 2 beta and its conditional law by at most beta/2 in variation (variance of a linear statistic at most a quarter of the squared speed); eighteen partners; a minimal mismatch coupling gives p_e <= (beta/2) sum p_j; a hidden link next to C needs at least s - 1 steps to reach Sigma. Per square 12 beta alpha^(s-1)/(1-alpha), at most 1536 s^3 squares. | accept; arithmetic reproduced (1/32 at beta = 1/18, s = 32) |
| Section 6 | 4/128 = 1/32; the two-copy ratio is tanh of half the log cross ratio; 6 beta d per moved link. | accept |

### 1.3 YM-GLUE6j

Here the source cell is free, the revealed cells P carry the values of one Wilson configuration, and p_y(x) is the conditional density of the source given P and the separator.

| Item | What was checked | Verdict |
|---|---|---|
| (2) | The terms that meet C and not I depend on (x, z) only (same separation as in YM-GLUE6h; checked again by the program). So the law of (x, y, R) given P has density exp(H_z(x)) K_z(x,y) W_P(y,R), and (2) is the law of X given P and y. | accept |
| (3), (4) | For a prior on two inputs the posterior variance of the input bit, divided by its prior variance, is h; so r^2 = 1 - h. For a function of X with conditional means m_y and variances v_y this gives u(1-u)(m_y - m_y')^2 <= q[(1-u) v_y + u v_y'], and the minimum over u gives \|m_y - m_y'\| <= q^(1/2)(v_y^(1/2) + v_y'^(1/2)). Intervals that meet pairwise have a common point c, so Var(m) <= E(m - c)^2 <= q E v and r^2 <= q/(1+q) for every prior. | accept; sharpness for two inputs reproduced |
| (5) | Both conditional expectations of a two-input experiment contract oscillations by tanh(Delta_z/4); their composition acts on the centered input by r^2. So q = r^2/(1-r^2) <= sinh^2(Delta_z/4). | accept; reproduced on random channels |
| (6) | g = E[f \| P, Sigma] = E[f \| P, X, N]; A(C,P) <= r^2 Var(g \| P) = r^2 (A(C,P) + E[Var(g \| P, X) \| P]); the last variance is the sum of the martingale increments, which are the A(Y_i, P_i). The cost q(z) is measurable with respect to P. | accept |
| (7) | Centers along a path are distinct, the first step has at most 80 children and a later step at most 79. Each cost is measurable before its cell is revealed, so the tower property gives the expectation of the product under the one Wilson law. | accept |
| (8) and the color argument | Cells with equal residues modulo three have disjoint boxes (81 colors when the counts are multiples of three, 625 in general). Conditioning outside one box leaves the other costs of the same color measurable; Hoelder with one factor per color gives b^n. | accept |
| (9), (1) | Variance of the band predictor is the sum of E A over the band cells; Cauchy-Schwarz gives lambda^((d-1)/2), hence the factor two in the exponent 1/(2s). | accept |
| Section 5, numbers | sinh^2(1/10) < 1/99; sinh^2(1/128) < 1/16383. | accept; reproduced |

### 1.4 Constants and geometry, recomputed

`ledger/evidence/YM-GLUE11/review_checks.rs` (one file, `rustc -O`, no dependencies; output `review_checks.txt`, last line `ALL CHECKS PASSED`).

1. **Count matrix.** All 80 x 80 pairs of steps enumerated. The row depends only on the number of nonzero coordinates of the incoming step and equals the stated M. Row sums 27, 45, 57, 65. The largest ratio (M w)_i/w_i is 54.6. The Perron root of M is 54.2397 (double precision), so the recursion closes exactly when tanh(Delta/4) < 1/54.24, that is Delta < .07376. The stated value 1/16 = .0625 is sufficient and leaves a margin of 18 percent.
2. **Separation.** Two periodic lattices with cells of unequal widths (s = 2, widths 2 and 3; s = 3, widths 3 to 5), three sources each, sixteen pinned masks each (none, the box of a parent for two steps of each of the four types, the time band, six pseudo-random masks). For all 96 cases, over all plaquettes: none meets C and Sigma, C and R, or I and R; every plaquette that meets I reads only B; every plaquette that meets C and not I reads only C and pinned cells of B; the anchor distance from C to Sigma is at least s and from a hidden link next to C at least s - 1; every free cell of B carries separator links. The number of plaquettes that meet both C and I was at most 323 (s = 2) and 1346 (s = 3), against the bound 1536 s^3 = 12288 and 41472 used in (8).
3. **Arithmetic of (8).** The right side at beta = 1/18, s = 32 is 1/32 exactly.
4. **YM-GLUE6j.** 80 = 3^4 - 1, 79, 624 = 5^4 - 1; the coloring modulo three on two tori; r^2 = 1 - h for two inputs (error below 10^-15); inequality (4) on 20,000 random priors over 4000 random finite channels (largest r^2 - q/(1+q) is -4 x 10^-10, so the bound is attained up to rounding and never exceeded); inequality (5) on the same channels; the two examples of the note (the rows (eta, 1-eta), (eta^2, 1-eta^2), and the symmetric channel with q = 2).

### 1.5 Pin sets, redrawn pins, order of limits

- **YM-GLUE6h** never takes an expectation over a pin. D(C, P; f) is a supremum over the values of all pinned cells, the conditional laws are the everywhere defined densities, and the pinned set only grows. The first inequality of (4) fixes the common pins before it takes the oscillation of g; the second moves y to y' one cell at a time and bounds each step by the supremum that defines D. No pin is redrawn.
- **YM-GLUE6j** conditions on the values of one Wilson configuration. Inequality (6) is exact martingale algebra in an increasing family of sigma-fields. The moment condition (8) is used only after the expectation in (7) is written as the expectation of a product of functions of that one configuration; conditioning outside a box then integrates the configuration inside the box, including the cells that served as pins for that factor. This is legitimate because (7) is already an unconditional expectation. No pin is redrawn while (6) is iterated.
- **Limits.** Both notes take the time period to infinity first, at a fixed spatial torus and a fixed separation, and then the separation. The factor M_s (YM-GLUE6h) and its square root (YM-GLUE6j) are fixed in the second limit. Neither note claims a bound that is uniform in the period at finite separation, and none is needed.

### 1.6 Precisions (no change to a statement is required)

1. **YM-GLUE6h, threshold.** The number that the recursion needs is Delta < 4 artanh(1/54.24) = .0738. Anyone who tests the criterion numerically should compare with this number and say so.
2. **Both notes, size of the tested region.** The local test reads a box of three cells per axis, between 3s and 6s - 3 sites, and must hold for every shape. At s = 2 this is 6 to 9 sites per axis. The notes say this; I repeat it because section 2 depends on it.
3. **YM-GLUE6j, what is still a supremum.** The cost q(z) is a maximum over all pairs of separator inputs, and (8) is a supremum over the exterior of the box. Only the pins z are averaged. Section 2 returns to this.

### 1.7 The two controls

**A thin torus that is ordered.** Both criteria apply to spatial tori with at least five cells of width at least s per axis (six for the 81 colors), so with every side at least 5s >= 10 sites. The program records order on tori with a side of at most five sites at this coupling (YM-GLUE1, item 4, computed), and no order at six.
So the criteria are silent on the ordered tori of this coupling, and no contradiction arises from them. At a larger coupling at which a side of 5s sites is ordered, the conclusion (7) is false on the torus 5s x L x L for large L (the correlation of the loop that winds around the short side does not decay in time), so the hypothesis must fail there.
It does, for a local reason: the buffer between the source and the separator is then thinner than the length over which the theory orders.

**A massless Gaussian field.** Replace the links by a real field phi on the sites with density exp(-(beta/2) sum (phi_a - phi_b)^2) and keep the cells, the source, the separator and the hidden set. Then log K_z(x,y) is a quadratic form, and the log cross ratio is beta (x - x')^T B (y - y') with a matrix B of nonnegative entries (the harmonic weights between the source and the separator).

- With unbounded values the supremum (2) of YM-GLUE6h is infinite at every s. With values in [-1, 1] it is 4 beta times the sum of the entries of B, which is the capacity of the condenser formed by C and Sigma: of the order s^(D-2), so it grows like s^2 in four dimensions.
- For YM-GLUE6j the two conditional laws of the source are Gaussian with the same covariance, and their overlap depends only on the squared distance d^2 = beta (y - y')^T B^T A^(-1) B (y - y') of their means in the norm of that covariance (beta A is the precision of the source given the separator). When no other cell is pinned and y - y' is the constant 2, the mean moves by the constant 2 and d^2 is 4 beta times the same capacity. So q grows with s.

**Both tests fail for a massless Gaussian field at every scale, and fail by more as s grows.** They differ in this from the one-scale core test of YM-GLUE10, which a massless field passes: the supremum over the separator inputs is what excludes the massless field.
With a mass m the entries of B decay like exp(-m s), the capacity becomes of the order s^(D-1) m exp(-m s), and both tests pass at large s. The power of s in front of the exponential is the subject of Part 2.

## Part 2. Can either criterion hold at some cell size?

The question of the packet: suppose SU(2) at beta = 2.3898 has a gap and a finite correlation length. Does the uniform test of YM-GLUE6h, or the moment test (8) of YM-GLUE6j, then hold for some cell size s?
Both tests are sufficient conditions. A test that fails at every s that a computation can reach is not a route to a certificate, whatever happens beyond.
The simulations were registered before the program existed (`ledger/evidence/YM-GLUE11/registration.md`, commit `7a238e8e`); rules, predictions and outcomes are in section 2.8.

### 2.1 What the uniform test measures, and its expected size (question (a))

Let x and x' differ on a set of pinned links, and let A be the sum of the plaquettes of the kernel that contain one of these links, taken with the link at x minus the same with the link at x'. Interpolate the action between the two sources as in YM-GLUE6h, section 5. Then, exactly,

    log cross ratio = beta * integral over tau in [0,1] of ( <A>_(tau,y) - <A>_(tau,y') ),

where the mean is taken in the interpolated kernel with the separator at y or at y'. So the log cross ratio is beta times (the number of plaquettes next to the source cell on which the two sources differ) times (the change of the mean of such a plaquette when the separator changes). Three factors follow.

1. **Surface factor.** The source cell has up to eight faces of between s^3 and (2s-1)^3 sites, with three plaquettes of the kernel per site and face. On the slab mask with regular cells the count for the pattern used below is 8, 30, 64 at s = 2, 3, 4, close to s^3.
2. **Decay.** In a theory with a gap the change of a mean next to the source, caused by a change of the separator at distance s, is a exp(-m s) for large s, where m is the smallest rate at which the influence of a boundary decays into the region. It is at most the mass gap, and it is the mass gap unless the pins create a slower mode along a wall (section 2.4).
3. **Amplitude.** The supremum may use pins that change the neighborhood of a boundary by order one, so a is of order one in general. It is not small merely because typical correlations of plaquettes are small.

So the expected law is Delta(s) = c s^3 exp(-m s), and the test can first hold where this falls below .0738. With m = 1 per lattice spacing that is s = 10 for c = 1 and s = 13 for c = 10; each factor of ten in c adds three sites.
For a massless field there is no exponential and the quantity grows like s^2 (section 1.7). For a wall that orders the adjacent layer it grows like s (section 2.4).

**Which m.** I use no mass from the literature. Section 2.2 measures the decay of the tested quantity itself at the benchmark coupling.

### 2.2 The uniform test at 2.3898: measured at s = 2, 3, 4

**Mask.** The child of one step in the time direction, regular cells of width s: the whole box of the parent is pinned and the 27 free neighbors form one slab (row sum 27 of the count matrix; reached, for instance, by the first child above a cell of the time band). The kernel is the one of YM-GLUE6h (1) for this mask: wall layer at the bottom, hidden slab of thickness s and lateral side 3s, separator on the top layer and on the lateral faces.

**Pins.** T: links equal to 1. F: signs with flux -1 through every plaquette. Common pins z = T. Source x = T against x' = F on the lateral links of the footprint of the source cell. Separator y = T against y' = F on the top layer.

**Method.** The identity of section 2.1, six-point Gauss-Legendre rule in tau, twelve independent runs per number. The number is computed twice: with the coupling of the source plaquettes integrated (separator T against F), and with the coupling of the plaquettes under the top layer integrated (source T against F). The two computations share no run and no observable.

| s | hidden links | Delta_TF, source side | Delta_TF, separator side | per site of the footprint | needed |
|---|---|---|---|---|---|
| 2 | 256 | 2.934 +- .005 | 2.930 +- .014 | .367 | < .0738 |
| 3 | 2744 | 2.233 +- .021 | 2.220 +- .060 | .083 | < .0738 |
| 4 | 12000 | 1.835 +- .053 | 2.15 +- .15 | .029 | < .0738 |

**The uniform test of YM-GLUE6h fails on a reachable mask at s = 2, 3 and 4 (measured)**, by factors of 40, 30 and 25. At s = 2 this agrees with the analytic obstruction YM-GLUE6k. The two estimates agree within 0.3, 0.2 and 2.0 combined standard errors.

**Decay.** From s = 2 to 3 to 4 the value per site of the footprint falls by the factors 4.4 and 2.8, and the surface factor grows by 3.4 and 2.4: the tested quantity falls only from 2.93 to 2.23 to 1.87 (the last number is the weighted mean of the two estimates). The same interaction was measured per wall site between two full walls at distance h, with lateral period 8 and no lateral separator:

| h | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| phi(h) | .27394(34) | .06745(31) | .02390(38) | .01086(46) | .00637(49) |
| phi(h)/phi(h+1) | 4.06(2) | 2.82(5) | 2.20(10) | 1.71(15) | |

The rate log(phi(h)/phi(h+1)) falls from 1.40 to 1.04, .79 and .53 and has not settled at h = 6.
*Caveat.* At lateral period 8 a state that winds the period can be exchanged between two pinned walls, because pinned walls break the center symmetry of the lateral directions; with the string tension that the program quotes at beta = 2.4 (YM-O04: .0722 in lattice units, source-claims) its energy is about .5 in lattice units, half of what a scalar glueball is expected to have. The numbers at h = 5 and 6 may therefore overestimate the interaction in a wide box. I did not measure a second lateral period.

*Corrections from YM-GLUE11r (`6cdf4c78`, measured there, not by me).* (1) With 24 nodes in tau instead of six the value at h = 4 and period 8 is .0258(4), not .0239(4): the integrand has a narrow peak near tau = .47 that falls between two of the six nodes. At h = 2 and 3 the six-point rule is accurate. The error makes the interaction look weaker. In the box form at s = 4 it would explain why the source side (1.835) lies below the separator side (2.15). (2) At lateral period 12 the interaction is .0226(7) at h = 4 and .0076(6) at h = 5, against .0258(4) and .0122(6) at period 8. So the caveat is real: the factor from h = 4 to 5 is 3.0(3), and the factors 2.20 and 1.71 of the table belong to the narrow box. The sentence "every factor measured at a larger distance is smaller" in the next paragraph is therefore wrong for a wide box.

**Where the test could first hold (extrapolated, not measured).** Take the assumption most favorable to the criterion: beyond s = 4 the value per site keeps falling by the factor 2.8 per unit of s. This is the factor measured between distances 3 and 4 in both tables, and every factor measured at a larger distance is smaller. Then Delta_TF(s) = 1.87 (s/4)^3 2.8^(4-s), which is 1.30, .81, .46, .24, .12 at s = 5, ..., 9 and .061 at s = 10.
So for this one quadruple the test fails up to s = 9 and can first hold at s = 10. With the factor 2.2 measured between h = 4 and 5 at period 8 the first s would be 13; that factor is an effect of the narrow box (see the corrections above). With the factor 3.0(3) of period 12 the extrapolation gives .19, .088 and .040 at s = 8, 9, 10, so the first s is again 10. The supremum over all pins and masks is at least the value for this quadruple.
At s = 10 the tested box has between 30 and 57 sites per axis, the hidden region of the slab mask with regular cells has about 800,000 links, and the test is a supremum over the values of some hundred thousand pinned links.

### 2.3 The moment test at 2.3898: measured on the empty mask

On the mask without pinned cells (the first cell of the time band) the cost q of YM-GLUE6j is a number, and (8) requires q <= b < 1/79 = .01266 there, for every exponent L.
For two separator inputs y, y' and any function phi of the links of the source cell with means m, m' and variances V, V', the prior of weight 1/2 on each input and inequality (4) of YM-GLUE6j give q >= (m - m')^2 / (2 (V + V')).
Simulation 2 evaluates this bound in the open box of (3s)^4 sites with y = T and y' = F (the four-dimensional pattern) on the whole separator and phi the sum of the plaquettes of the source cell.

| s | box | plaquettes in the cell | m - m' | V, V' | lower bound for q | needed |
|---|---|---|---|---|---|---|
| 2 | 6^4 | 24 | 1.057 | 2.65, 3.46 | .0915 +- .0006 | < .01266 |
| 3 | 9^4 | 216 | 2.261 | 31.1, 34.0 | .0392 +- .0007 | < .01266 |
| 4 | 12^4 | 840 | 3.190 | 135.8, 141.3 | .0184 +- .0009 | < .01266 |
| 5 | 15^4 | 2184 | 3.057 | 373.0, 377.1 | .0062 +- .0008 | < .01266 |

**The test (8) of YM-GLUE6j fails on the empty mask at s = 2, 3 and 4 (measured).** At s = 5 this bound is below the threshold and decides nothing: it uses one pair of inputs and one function, and q is a maximum over all pairs and all functions.
The bound falls by the factors 2.3, 2.1 and 3.0 per unit of s. A sum of N plaquettes, each shifted by delta, has (m - m')^2/V of the order N delta^2: again a surface factor times the square of an influence, s^3 exp(-2 m s).
Masks with one or two pinned neighbors, which occur at every depth of a path, were not simulated. The weaker hypothesis of YM-GLUE6j, a bound on the path sums, is not refuted by one large factor at the start of a path and is not tested here.
For s = 4 and 5 the table uses the plaquettes with an anchor on the outer layer of the cell, which give the larger bound; with all 864 and 2400 plaquettes it is .0182 and .0059.

**The variant YM-GLUE6v (simulation 2b, registered as an addendum before its runs).** YM-GLUE6v keeps the Wilson law of the separator and takes the supremum over mixtures of two configurations e, e' of the one-site exterior layer of the box. I did not review that note. By its (2), with weight 1/2 on each exterior, its cost satisfies the same inequality with the means and variances of phi under the two exteriors: the explained variance is at least (m_e - m_e')^2/4 and the residual variance at most (V_e + V_e')/2. The geometry is that of simulation 2 with the pinned layer one site farther from the cell.

| s | box | m_e - m_e' | V_e, V_e' | lower bound for the cost | needed |
|---|---|---|---|---|---|
| 2 | 8^4 | .319 | 2.81, 3.08 | .0087 +- .0002 | < .01266 |
| 3 | 11^4 | .997 | 31.9, 33.2 | .0076 +- .0003 | < .01266 |

**This bound does not refute YM-GLUE6v at s = 2 or 3.** It is 68 and 60 percent of the threshold, from one pair of exteriors and one function, so the test is not shown to hold either, and it does not fall from s = 2 to s = 3. One site of distance lowers the bound by a factor of ten at s = 2 and of five at s = 3.
The structure is unchanged: the bound is a surface factor times the square of an influence. What changes is that the influence is taken one site farther out.

### 2.4 The supremum over wall pins (question (b))

On the slab mask the kernel reads the pinned side only through the top site layer of the wall. Write T'_l for the lateral links of that layer after the links in direction 0 have been gauged to 1 (YM-GLUE6h, section 1, allows this). The kernel depends on the wall only through the field T' up to gauge transformations of the layer, and the supremum (2) runs over every such field.

**(i) A wall of signs leaves a continuous symmetry (exact).** If every pinned link that the kernel reads is +1 or -1, the weight of the hidden links is invariant under the conjugation of all hidden links by one element g of SU(2). For a lateral link l of the first hidden layer the vector part of T'_l U_l is rotated by g. The layer carries an order parameter for SO(3).
A wall whose holonomies do not all commute leaves no symmetry, and a wall with commuting holonomies leaves U(1) or SO(3). So a single wall leaves no discrete internal symmetry, and the mechanism of YM-R111 (two ground states exchanged by a sign, Peierls estimate) has no analog here: that note pins the links between two fixed layers, and here only one layer is fixed.

**(ii) With flux -1 through every wall plaquette, no maximizer of the action is symmetric (paper proof, no second reader).** Take T' = eta, signs with flux -1 through every plaquette, and a separator equal to 1 (or none). Count the action in units of beta per site of the wall.
- *Central configurations.* If every hidden link is a sign zeta, let n_p be the number of links of a plaquette p of the first layer with eta zeta = -1. The plaquette is +1 exactly when n_p is odd. Each link lies in four plaquettes of the layer, so the wall terms and the plaquettes of the first layer add up to the sum over p of (4 - 2 n_p)/4 + (plaquette). This is at most 3/2 per plaquette (at n_p = 1), so at most 9/2 per site.
- *A flat configuration that is not central.* With the Pauli matrices s_k put Lambda_w = (i s_3)^(-w_3) (i s_2)^(-w_2) (i s_1)^(-w_1). Then Lambda_w Lambda_(w+mu)^(-1) = eta'_mu(w) i s_mu, where eta' = ((-1)^(w_2+w_3), (-1)^(w_3), 1) are signs with flux -1; they differ from eta by a change of sign at sites. With n = (1,1,1)/3^(1/2) put U_mu(w) = Lambda_w^(-1) (i n.s) Lambda_(w+mu) on the first layer and continue it as a pure gauge to the separator. All hidden plaquettes are +1, and each wall term is the half trace of (i n.s)(i s_mu)^(-1), which is 3^(-1/2). The same terms now add up to 3^(1/2) + 3 = 4.73 per site, and every other term has its largest possible value.
So every maximizer has a link that is not central. No maximizer is invariant under the symmetry, and the maximizers form orbits of SO(3) of dimension at least two (three for the configuration above, whose links do not commute).

**(iii) Consequence at large beta (an argument, not a proof).** At large beta the hidden links stay close to a maximizer. A rotation g(w) that varies along the wall, applied to all hidden links above w, is a gauge transformation of the hidden region and changes only the wall terms. So the orientation is a field with values in SO(3) on a three-dimensional lattice, with a stiffness of the order beta/3^(1/2) from the wall terms, and no term of the bulk action disorders it.
Three-dimensional models with a continuous symmetry order when the stiffness is large. In the ordered state, choose the source pins x as a noncentral seed that prefers one orientation, x' as the rotated seed, and y, y' the same on the lateral separator. The log cross ratio is then twice the free energy of a twist by a fixed angle over the distance s through a cross section of the order s^2. It is of the order beta s and grows with s.
**So at large beta the uniform test should fail at every cell size**, in particular along any family of couplings that tends to the continuum limit with the physical cell size fixed. What has a paper proof is (i) and (ii). Long-range order for a continuous symmetry in this model is not proved; infrared bounds need a structure that this model does not have.

**(iv) Measured (simulation 3).** Wall at the bottom, four free layers, nothing above, lateral period L. Phi^2 is the mean square of the 24 sublattice averages of the vector part of T'_l U_l in the first layer; without order Phi^2 L^3/8 is constant in L, with order Phi^2 is constant. xi is the second-moment correlation length in sites.

| wall | beta | Phi^2 at L = 8, 12, 16 | xi at L = 8, 12, 16 | xi/L at L = 8, 16 | rule O |
|---|---|---|---|---|---|
| F | 2.3898 | .011091(10), .003285(4), .001384(2) | .20, .20, .16 | .024, .010 | no order |
| F | 3 | .012207(21), .003622(5), .001522(3) | .38, .39, .37 | .047, .023 | no order |
| F | 4 | .0558(5), .0330(9), .0224(12) | 2.51(2), 4.50(8), 6.65(22) | .314(2), .416(14) | undecided |
| F | 6 | .25300(15), .23905(19), .23313(14) | 7.2, 15.0, 25.0 | .906, 1.561 | order |
| T | 2.3898 | .007827(5), -, .000979(1) | .30, -, .35 | .038, .022 | no order |
| T | 6 | .003538(4), -, .000443(1) | .40, -, .54 | .050, .034 | no order |

At beta = 6 the frustrated wall orders the layer on these lattices: Phi^2 stays near .24 while the number of sites grows by a factor of eight, and the mean of the half trace of T'_l U_l is .537, close to the value 3^(-1/2) = .577 of the flat configuration of (ii). At beta = 3 there is no order. At beta = 4 the correlation length grows faster than L and Phi^2 falls like L^(-1.3): close to the onset, on the ordered side if the trend continues; the chains at beta = 4 move slowly and their errors are probably underestimated.
So the onset of order next to this wall lies between beta = 3 and about 4, measured with four free layers and sides up to 16. This is the measured support for (iii).

At the benchmark coupling the frustrated wall does not order the layer: the correlation length of the order parameter is a fraction of a site, and Phi^2 L^3/8 is .7098, .7096, .7086 at L = 8, 12, 16. The trivial wall likewise.
The difference between the two walls in the mean plaquette of the layers (L = 16) is .0961, .0157, .0042, .0013 in layers 1 to 4, and .3090, .0310, .0066, .0017 for the plaquettes that join layer k - 1 to layer k. After the first layer the difference falls by a factor between 3.3 and 4.7 per layer, a rate of 1.2 to 1.5 per site (the fourth layer is the free end of the lattice).
**So at 2.3898 the candidate of the packet does not kill the uniform test.** This says nothing about other walls. The supremum over all wall fields is not decided at the benchmark, and I see no way to decide it. At couplings near the onset (between 3 and 4 for this wall) the correlation length along the wall is large, and the uniform test then fails up to correspondingly large s.

### 2.5 The moment test and rare pins (question (c))

Condition (8) of YM-GLUE6j bounds the 81st moment of q(z) by b^81 with b < 1/79, for the worst exterior of the box. By Markov's inequality it implies, for every Q,

    P( q(z) >= Q | exterior ) <= (b/Q)^81 < (79 Q)^(-81).

| Q | 1/70 | 1/50 | 1/30 | 1/10 | 1 |
|---|---|---|---|---|---|
| largest allowed probability of pins with q >= Q | 10^-4.3 | 10^-16.1 | 10^-34.1 | 10^-72.7 | 10^-153.7 |

So (8) is close to a supremum: pins with q above 1/50 must be rarer than 10^-16.

**Walls that order the layer do not break (8).** A wall of the kind of section 2.4 must be close to the frustrated pattern on the layer under the slab, of the order of 81 s^3 links. Under the Wilson law a wall plaquette of sign -1 costs a factor of the order exp(-2 beta), so the probability is below exp(-c beta s^3) with c of the order of a hundred. On such pins q is at most sinh^2(Delta_z/4) with Delta_z of the order beta s, so q^81 is at most exp(c' beta s) with c' of the order 40. The product is far below 79^(-81) for every s >= 2. A wall that is frustrated on a part only can order the layer only along a three-dimensional part, whose volume enters the exponent in the same way.
So the objection of section 2.4 kills the uniform test at large beta and leaves the moment test standing. These are estimates of orders of magnitude, not bounds.

**What (8) does not average.** The cost q(z) is still a maximum over all pairs of separator inputs, and (8) is a supremum over the exterior of the box. Only the pinned cells of the box are drawn from the Wilson law. Section 2.3 is the test of the test on the one mask that has no pinned cell.

### 2.6 Verdict (question (d))

**Neither criterion can serve as a certificate.** At 2.3898 the uniform test fails at cell sizes 2, 3 and 4 by factors of 25 to 40 and cannot hold before cell size 10, where the tested box has at least thirty sites per side and the test is still a worst case over every boundary value. The moment test with its worst case over separator values fails at cell sizes 2, 3 and 4. At large beta the uniform test should fail at every cell size.

In the words of the packet: not "worth pursuing at s about ...". The answer is "cannot work as a certificate, because the tested quantity carries the surface of the cell as a factor and so falls below its threshold only at several lattice spacings, beyond any exact evaluation".
The averaged form deserves a separate sentence. YM-GLUE6j averages the pins and keeps a worst case over separator inputs: refuted at s = 2, 3, 4. YM-GLUE6v moves that worst case one site outward: not refuted at s = 2 and 3, where one crude bound already reaches two thirds of the threshold, and plausibly true from a cell size of four or five on. It still has to hold for every mask, and for a mask with few pinned cells its kernel at s = 2 is an integral over the links of a box of 6^4 sites, about five thousand. The exact reductions under way (YM-GLUE6q, 6vq, 6vqh, 6vqt) treat a mask with one free neighbor. I see no way from there to the sparse masks, and a Monte Carlo estimate cannot bound a supremum.
So the averaged form is the only one of the three that could be true at a small cell size, and it is not checkable there.

What I recommend:
- Stop work on the uniform test of YM-GLUE6h at every s, and on the form of YM-GLUE6j with a maximum over separator inputs at s <= 4.
- Before more exact machinery is built for YM-GLUE6v at s = 2: say how the masks with few pinned cells are to be certified. If there is no answer, the machinery certifies one mask of a criterion that needs all of them.
- A statement of the kind "the cost of YM-GLUE6v is below 1/79 at s = 4 or 5 for typical pins" can be supported or refuted by simulation in an hour or two. It would be evidence for a gap of the same kind as the measurements the program already has, and not a proof.

### 2.7 What a criterion would need, to be true in a theory with a gap and checkable (in place of Part 3)

Part 3 of the packet (a form of YM-GLUE5d that asks for closeness only in the interior of a block) was to be done only if Part 2 left the shell route alive. It does not, so this section replaces it. It collects conditions; it proposes no criterion.

1. **No supremum over continuous pins.** A supremum over the values of a pinned surface brings in two things that the bulk theory does not control. The first is the surface factor: the tested quantity is a sum over the surface of the source, of the order s^3 exp(-m s), and falls below a fixed threshold only at about ten lattice spacings (section 2.2). The second is the boundary itself: pins can put the adjacent layer into a state that the bulk never visits (section 2.4), and whether that happens is a separate question at every coupling.
A criterion should read its pins from the Wilson law and treat exceptional pins by a bound on their probability. A moment of a quantity that is still maximized over a part of the pins, as in (8), does not do this for that part.
2. **A bounded number of tested functions.** The cost q compares the complete laws of a cell of s^4 sites, and its size is (number of surface variables) times (squared shift of each), a surface factor again (section 2.3). A test of the law of a fixed finite set of observables has no such factor; the seed of the program is of this kind (one ratio of partition functions with a center twist). The PI reported on December 24 a counterexample by Kimi showing that single links are not enough and the joint law of the core must be controlled. So the set of observables has to be rich enough to control the transfer matrix and small enough to carry no surface factor. I do not know such a set.
3. **A threshold that a massless field cannot meet.** By YM-GLUE10 a one-scale test of the influence of the exterior of a block on its core is passed by a massless field unless the threshold falls at least like K^(-D/2) in the ratio K of block to core. The shell tests avoid this only through their supremum (section 1.7). An averaged test must build K into its threshold or sum over the surface of the block.
4. **A region that no ordered torus contains.** By YM-GLUE1 the region and the links it conditions on need at least six sites per direction at 2.3898. Sections 2.2 and 2.3 add that the uniform test needs cells of about ten sites and the moment test of YM-GLUE6j more than four, so boxes of thirty and of at least fifteen sites per direction; for YM-GLUE6v the measurements give no lower limit beyond s = 2.
5. **A way to check it.** Exact or certified evaluation at this coupling reaches graphs of a few dozen links (the two-corner graphs of YM-N41F11 and F12). A box of six sites per direction has 5184 links. So no criterion of the one-scale conditional kind is both true and exactly checkable with the tools the program has; item 6 of YM-GLUE1 reached the same conclusion for the transport criterion.
What could close this factor of a hundred in the number of links is an inequality that holds for the Wilson action at every coupling and reduces a statement on a large region to independent statements on small ones. The program has two such tools, reflection positivity (the chessboard estimates of YM-R111 and YM-GLUE6ja, the trace inequalities behind the seed recursion) and the positivity of the transfer matrix. Monotonicity in the boundary values, which makes finite-size criteria checkable for Ising-type models because the extreme boundary values are the worst ones, is not known for SU(2).
6. **Order of work.** Before more is proved about a new criterion, its tested quantity should be measured at the benchmark at s = 2, 3, 4, against its own threshold, with the program of this note or a similar one: minutes on four threads. The uniform test would have been set aside on the first day by such a measurement (2.9 against .074 at s = 2), and the step from YM-GLUE6j to YM-GLUE6v would have been seen to matter (.092 against .0087).

None of this bears on whether the theory has a gap. It concerns only which finite statements can stand in for it.

### 2.8 Registered rules, predictions and outcomes

Registration `7a238e8e`; program `Rust/lattice-gauge/examples/ym_glue11_walls.rs` (committed at `ba004658` before the runs of s = 4 and later; the runs of s = 2 and 3 used the same source); outputs and exact commands in `ledger/evidence/YM-GLUE11/` (`commands.md`).

| Item | Registered | Outcome |
|---|---|---|
| V1 | mean plaquette on 6^4 against the `wilson` module within three standard errors | pass: .628849(118) against .629192(90), 2.3 standard errors; repeated with 13 times the iterations because of that value: .629037(38) against .629080(39), 0.8 |
| V2 | beta = 0: mean 0 and mean square 1/4 | pass |
| V3 = U4 at s = 2 | the two estimates of Delta_TF agree | pass (0.3 standard errors) |
| Rule U | refuted at s if both estimates exceed .0738 by three standard errors | refuted at s = 2, 3, 4 |
| U1 | Delta > .5 at s = 2, > .2 at s = 3 | holds (2.93, 2.23) |
| U2 | Delta > .0738 at s = 4 | holds (1.84, 2.15) |
| U3 | phi falls by a factor between 1.6 and 4.5 per layer from h = 3 to 6 | holds (2.82, 2.20, 1.71); I had not expected the factor to keep falling |
| U4 | agreement within three combined standard errors at every s | holds (0.3, 0.2, 2.0) |
| Rule M | refuted at s if the bound exceeds 1/79 by three standard errors | refuted at s = 2, 3, 4; not at s = 5 |
| M1, M2 | bound above 1/79 at s = 2, 3 and at s = 4 | hold |
| M3 | bound at s = 5 within a factor 4 of 1/79 | holds (.0062, a factor 2.0 below) |
| Rule M', addendum 1 | the same for the cost of YM-GLUE6v, pinned layer one site farther out; predicted: bound between .003 and .010, no refutation | holds: .0087 at s = 2, .0076 at s = 3; not refuted |
| Rule O | order or no order from xi/L and Phi^2 at L = 8 and 16 | no order at beta = 2.3898 and 3; undecided at 4; order at 6 (frustrated wall). No order for the trivial wall at 2.3898 and 6 |
| O1 | no order at 2.3898 | holds |
| O2 | order at beta = 6 | holds |
| O3 | trivial wall: no order, xi <= 2 | holds (xi between .30 and .54) |
| O4 | difference of the mean plaquettes of the two walls falls by at least 2 per layer at 2.3898 | holds (6.1, 3.7, 3.3 for the layers; 10, 4.7, 3.9 for the joining plaquettes) |

Deviations from the registration: (1) the box form of simulation 1 at s = 5 was not run; (2) iteration counts were fixed after the timing pilot, as registered, and are in the outputs; (3) one batch (s = 4 from the separator side chained with the periodic runs at h = 2, 3, 4) took nineteen minutes, above the fifteen that I had set myself; (4) simulation 2b was added by an addendum to the registration (commit `8f5cbff8`) after the results of simulation 2 were known and before its own runs; its first version misstated its time by two minutes, corrected in the file.

## Not done, not checked

- **Part 3** of the packet, by the rule of the packet (section 2.7 replaces it).
- The simulation program has been read by one reader of the same model family (YM-GLUE11r), who also replicated sixteen numbers with a second program. No reader of another family.
- Simulation 1 uses one quadruple of pins on one mask. Other quadruples can only raise the lower bound for the supremum. The box form at s = 5 and a second lateral period for the periodic form were not run; the caveat of section 2.2 stands.
- Simulations 2 and 2b use the mask without pinned cells, one pair of inputs and one function. Masks with pinned neighbors, the 81st moment over pins, the correlation of the source with the free separator under one exterior (the other term of the cost of YM-GLUE6v) and the path sums of YM-GLUE6j were not simulated.
- Section 2.4 (iii) is an argument. The order at large beta is measured on lattices of side at most 16 with four free layers, and is not proved.
- The supremum over all wall fields at 2.3898 is not decided.
- The transfer-matrix facts behind (7) of YM-GLUE6h and (1) of YM-GLUE6j were not rederived.
- YM-GLUE6k, 6l, 6u and 6v were read and not reviewed here.
- No statement of this note is checked in Lean.
