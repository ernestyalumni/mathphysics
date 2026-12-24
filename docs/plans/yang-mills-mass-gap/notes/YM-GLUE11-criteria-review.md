# YM-GLUE11. Review of YM-GLUE6h and YM-GLUE6j, and whether either criterion can hold at some cell size

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Packet YM-GLUE11, branch `ym/YM-GLUE11-claude-mac-criteria-review` from `87b579ab3`.
Objects: YM-GLUE6h at `cd9215d3c` and YM-GLUE6j at `49c0cffc9`, both by a Codex session. The reviewer belongs to another model family than the author.
SU(2) Wilson action, weight exp(beta sum_p w_p), w_p the half trace of the plaquette, beta = 11949/5000 = 2.3898 where a number is needed.

## Result

**Part 1 (review).** Both notes are correct as stated. I accept every theorem of YM-GLUE6h and of YM-GLUE6j and ask for no change to a statement; three precisions are listed in section 1.6.
All constants were rederived by hand and then recomputed by a program written from the statements (`ledger/evidence/YM-GLUE11/review_checks.rs`).
Neither note claims that its hypothesis holds at beta = 2.3898, and nothing in this review suggests that it does.

**Part 2 (can either criterion hold at some cell size) is not written yet.** It follows in the next commits of this branch.

## Labels

| Statement | Label |
|---|---|
| The implications of YM-GLUE6h (its (4), (5), (7), (8)) and of YM-GLUE6j (its (4) to (9), (1)) | paper proofs, **accepted** here by a reader of another model family by rederivation; **conjectured** by the rule of the program for paper proofs |
| The count matrix, M w, the initial counts, the arithmetic of (8), the separation claims on the lattices listed in section 1.4 | **reproduced** by `review_checks.rs` (integer enumeration, exact rationals) |
| Inequalities (4) and (5) of YM-GLUE6j on random finite channels | **reproduced** numerically (double precision); the proof is the paper argument |
| The transfer matrix of the Wilson action is positive with a simple vacuum (used by both notes through YM-GLUE6, section 3) | **source-claims**; not rederived here |
| Section 1.5, behavior of both tests for a massless Gaussian field | paper derivation in a model, **conjectured**, no second reader |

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

## Not done, not checked

- Part 2 of the packet (next commits).
- The transfer-matrix facts behind (7) of YM-GLUE6h and (1) of YM-GLUE6j were not rederived.
- YM-GLUE6k, YM-GLUE6l and YM-GLUE6u, which show failure at s = 2, were read and not reviewed here.
- No statement of this note is checked in Lean.
