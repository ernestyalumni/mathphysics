# YM-N40-opus-review. Cross-family review of N40, N38f and N38g

Reviewer: `claude-opus55-n40rev` (Claude Opus 5.5), December 21, 2026. The author is a Codex session.
Reviewed revisions: YM-N40 at 2a208e9e9 (first claim 903c05e24), YM-N38f at e96aa59ad, YM-N38g at
fa0c7454a, and the electric envelope of YM-N38b as an input of N38g. These commits precede the last
gathering. On `master` the same texts are at d52c039a5 (N40), 494908b04 (N38f), 4b2be6468 and d4ad4cabd
(N38g note and registration); the only difference found is one re-cited hash in N38b. The two
same-family reviews (7d4e52ebf and dfb406906) were not opened before the verdicts below were committed.

## Result

| Item | Verdict |
|---|---|
| N40, actual Wilson slice angle in a thin anisotropic window | **ACCEPT** |
| N38f, barrier for arbitrary endpoint tilts at stride one | **ACCEPT** |
| N38g, one-stride corner angle for \|beta_s\| <= .30, and the row-variance criterion | **ACCEPT** |
| N38b, only the envelope e_2 at temporal coupling 2.3898 | **ACCEPT** for this use |

No error was found in a claimed statement. I rederived every step used in the four statements, and two
registered programs tested the steps that a hand check could miss. The condition in N38g on N38b is
met: an independent directed computation gives e_2 <= .044840972, below the .044866443 that N38g uses.

None of the positive results reaches a continuum limit. The N40 window keeps
beta_s beta_t < 1/1602, so the bare coupling stays at g_0² > 160. The N38g criterion fails at large
isotropic coupling (section 3). The obstruction N38f is the only one of the three that persists as the
coupling grows, and it becomes exponentially stronger.

## Labels

The three theorems remain **conjectured** in the sense of the plan's README (a new natural-language proof
that no kernel and no named human expert has accepted). This note supplies the cross-family review. In
the tables below:

- **verified**: I rederived the step and found it correct;
- **computed**: in addition, a registered program of this review tested it;
- **source**: compared with the cited source at the stated place;
- **not checked**: stated as such.

The additions of this review (the arbitrary-period form in section 1, and the statements on growing
coupling in sections 1 to 3) are **conjectured** and have had no review.

## Evidence

Registration, sources and outputs are in `ledger/evidence/YM-N40-opus-review/`. The programs are
`Rust/exact-transfer/examples/ym_n40_opus_review.rs` and `ym_n38_opus_review.rs`, registered at 4b165a64d
and corrected at fbf1df2f8. From `Rust/exact-transfer`:

    rustc --edition 2021 -O -C overflow-checks=on -o <binary> examples/ym_n40_opus_review.rs
    rustc --edition 2021 -O -C overflow-checks=on -o <binary> examples/ym_n38_opus_review.rs

The runs took 11 s and about 80 s on one core. Run 1 of the first program reported 180 violations. All
of them came from its own eigenvalue iteration, in cases where the true eigenvalue is below round-off.
The correction was committed before run 2, which reports none. Both runs are kept.

### 1. N40

Notation: x_e are the coarse spatial links, g_v the slab frames, s_e the slab-edge seeds, w the slab
length, a = tanh|beta_s|, t = (W_max - 1)a, and epsilon >= ||p_w - 1||_infinity.

| Step | Status |
|---|---|
| Joint law of the cut slices equals the lifted law with one frame per site and slab and one seed per slab edge, the return slab included | verified; the slab identity is computed exactly in Z2 (two squares sharing an edge, 48 endpoint pairs) |
| Axial end points x_e and g_v y_e g_w'^{-1}; bridge density p_w; a Borel bridge map suffices | verified; source: YM-R71, first evidence section, at 365c97ce9 |
| A factor of logarithmic oscillation H contributes at most tanh(H/2) to a single-site influence; the charges are a and epsilon | verified; computed in the one-square Z2 slab, where the charge is attained |
| Incidence table | verified; computed on periodic tori of side 3, 4, 5, all entries equal |
| Unweighted rows 6 eps + 12a + 120t, 18 eps + 180t, 60t; weighted rows (1) with weights 2, 3, 1 | verified |
| Comparison matrix (2), row convention, coupling proof | verified; source: Rebeschini and van Handel, arXiv:1308.4117, Corollary 2.6, same index convention |
| First-hit bound alpha^r; every dependency changes time by at most one slab | verified |
| N(Lf) <= alpha^r N(f) with no volume factor | verified; computed on pinned Z2 rings with no violation, and attained to 1.2 x 10^-5 with frames fixed |
| Bounded eigenfunctions, so the centered K_1 <= alpha^{2r} | verified |
| a_n <= exp[-n/(1+beta_t)] and epsilon at d = ceil(6(1+beta_t)) | verified; source: YM-R98 section 1 at 365c97ce9 |
| Endpoints 1/267, and stride ten at 1/2000 | verified; computed in exact rational arithmetic |
| Six-link character | verified; computed exactly on the quaternion group |
| Fine Dirichlet histories and the invariant subspace | verified by reading; no computation |
| Remarks on YM-R552bg/bh/bi and CMV7h | not checked |

**Volume.** The step that could hide a volume factor is the sum over the varied boundary link j. Since
osc_j(Lf) <= sum_i osc_i(f) H_ij, summing over j gives N(Lf) <= sum_i osc_i(f) sum_j H_ij, and only
**row** sums of H occur. With row index i the influenced variable, these are the sums bounded by (1).
The weights equal two on both slices, so conjugation by the weights costs nothing. The seminorm N grows
with the volume but appears on both sides of the eigenvalue equation and cancels. The conclusion is
uniform in volume, period and pin.

**Frames.** The conditional law of the frames depends on the slice configuration. The proof keeps the
frames as free variables of the comparison, so this dependence is charged. A comparison made at fixed
frames and then averaged would omit it. This is the main content of N40 beyond the strip comparison of
YM-R98, which carries no frame variables.

**Return arc.** Given the pin B and U_1, the terminal slice depends only on the interval U_1, Y, B, and
the other arc integrates to a function of the fixed data. The reverse direction uses B, U_1, Y. Both are
true conditionals of the ring. The pin B is absorbing and equal in the two compared laws, so it
contributes no influence.

**The six-link character.** With the common edge fixed to one, averaging chi(P_A g P_B^{-1} g^{-1})
over g gives chi(P_A)chi(P_B)/2. This average is the orthogonal projection onto functions invariant
under separate conjugations, a space that contains all products of separate corner invariants. The
squared norms are 1 for the character, 1/4 for the projection and **3/4** for the residual. N40 is right
not to assign an eigenvalue to the residual. In gauge-invariant form the projection has a spin-zero part
on the common edge with squared norm 1/16 and a spin-one part with 3/16, so the residual has components
at the two electric eigenvalues a_1^6 and a_1^6 a_2.

**Constants.** At 1/267 the three rows are at most .529890, .575248 and .464419, against
1/sqrt 3 = .577350. The least integer that passes is 266. At stride ten the rows are .577319, .576808 and
.558000, and 2000 is the least integer that passes. The stated constants are therefore nearly the best
that (1) gives.

**Exact conditions of the theorem.** SU(2); beta_t >= 0; either sign of beta_s; a periodic cubic spatial
torus of side at least three, or an open subcomplex; a period and marked times that are multiples of d;
distinct slices for the pin, both ancestors and the terminal.

**A period that is not a multiple of d.** N40 states this only through W_min and W_max. A direct
corollary: if d|beta_s| <= 1/534, then every arc of at least d elementary steps can be cut into slabs of
length between d and 2d - 1, so 12a + 120t <= 240 d|beta_s|, and the same rows result. The comparison at
stride d then holds for every period, provided the arcs from the pin to the second ancestor and from the
terminal back to the pin each have length at least d. The least integer in place of 534 is 532. I suggest adding this sentence to N40, because
"all return slabs" in its present form means return arcs on the d-step grid.

**Growing coupling.** With d >= 6(1+beta_t) the window gives
beta_s beta_t <= beta_t/(1602(1+beta_t)) < 1/1602, hence g_0² = 4/sqrt(beta_s beta_t) > 160.1. The limit
beta_t -> infinity inside the window is the time-continuum limit of a strongly coupled Hamiltonian lattice
theory at **fixed spatial spacing**. On the isotropic line the blocked window with d = 7 ends at
beta = 1/1869, and the unblocked criterion ends at tanh beta = 1/18, beta = .0556.

A different choice of d does not help. The rows in (1) need 116 t < 1 and 14 epsilon < 1. Since
epsilon >= p_d(1) - 1 >= 4 a_1^d and -log a_1 = (3/(2 beta_t))(1 + o(1)), the second condition forces d to
grow at least linearly in beta_t, and the first then keeps beta_s beta_t bounded.

Sharper influence coefficients cannot repair the unblocked version either. At d = 1 the frames are the
temporal links, and the lifted law is the ordinary four-dimensional Wilson law. Let C_ek be the exact
single-site influences in total variation. A gauge transformation equal to -1 at one end of a link e
changes the seven other links there and maps the conditional law gamma of U_e to its image under
U -> -U. The other end point involves a disjoint set of links. At the configuration with all links equal
to one, gamma has density proportional to exp(6 beta cos theta), so

    sum_k C_ek >= 2 TV(gamma, -gamma) = 2 L_1(6 beta)/I_1(6 beta),

with L_1 the modified Struve function. The ratio is the mean of sign(cos theta) and increases with beta.
At 6 beta = 1.3 the positive series give L_1 > .40098 and I_1 < .79734, so the ratio exceeds 1/2. Hence
for isotropic beta >= .2167 every row sum exceeds one, the influence matrix of the periodic law has
spectral radius above one, and **no** choice of positive weights gives alpha < 1. This is the total
variation form of the lower bound in Lemma 139 and Theorem 140 of arXiv:2610.00341v7 (`main.tex`, lines
10657-10733); Corollary 141 there gives the corresponding statement in the geodesic metric for beta >= 8/3.
A surviving argument would need multi-link blocks whose conditional laws stay spread out at the running
coupling. N40 does not claim one.

### 2. N38f

| Step | Status |
|---|---|
| Barrier threshold m/M < 2 - sqrt 3 is equivalent to (M-m)/(M+m) > 1/sqrt 3 | verified |
| m = M - 2O, with O the sum over odd rim parity | verified |
| Feature squares 4 (cycle) and 12 (theta) at the identity; path lengths 3, 3, 4 and 2, 2, 2; the quadrilateral family | verified |
| Majorant 16 for each theta labeling, so subtracting 4(T_o + T_e) from the ceiling is legitimate | verified |
| Ceiling 2.203220927 is the spin sum and not the alternative bound | verified; computed: retained sum reproduced to all printed digits |
| Bessel enclosures and O > .791, M < 2.157, m/M < .267 | verified |
| The limiting binary law, and the five-slice model with time-dependent multipliers | verified |

**Direct values.** Two independent methods, a sum over spin labelings with squared 6j symbols and a
six-dimensional position-space quadrature over the three radial noises, agree to all twelve printed digits:

    D(+,+) = 2.117293920,  D(+,-) = .497939026,  O = .809677447,  ratio = .235177091 < .267949192.

Hence delta = (M-m)/(M+m) = .619201 and delta² = .383410 > 1/3. The barrier holds with a comfortable
margin and does not depend on the N38d ceiling, on which the note's own derivation is conditional.

**The enclosure correction.** With the earlier endpoint s < 1.429, the stated upper series for J gives
.938013, slightly above the claimed .938. With s = 1.42778601 < 1.428 it gives .937732. The correction at
e96aa59ad was needed for the written inequality and does not affect the conclusion.

**Meaning.** The statement excludes a method: no optimization over pins or over positive endpoint tilts
brings the one-step row total variation of this kernel below 1/sqrt 3. It says nothing against the
comparison for the homogeneous Wilson action, and N38g is consistent with it. In the N38g row the tilt is
F lambda, with F a mixture of kernel rows, and cannot concentrate at two central points.

**Growing coupling.** The barrier persists. Since Z(u) <= e^u, and the maximum over three unit
quaternions of sum_i cos theta_i + sum_{i<j}|g_i - g_j| is 6 (put R = |g_1+g_2+g_3|; the sum is at most
R + sqrt(3(9-R²)), which is maximal at R = 3/2), one has

    D(+,-) <= Z(beta_t)^{-9} e^{6 beta_t} <= C beta_t^{27/2} e^{-3 beta_t},    D(+,+) >= 1.

The computed local slope of -log(D(+,-)/D(+,+)) rises to 2.65 between beta_t = 6 and 7, consistent with a
limit of 3 and a logarithmic correction. Suppose the certificate v^{2d} <= 1/3 is applied with arbitrary
tilts at each elementary step, as in N38d. It then needs a stride d of order e^{3 beta_t} up to powers.
A fixed physical stride contains only of order e^{(3 pi²/11) beta} steps up to powers on the isotropic
SU(2) trajectory, and 3 pi²/11 = 2.692 < 3. **At fixed physical stride this method therefore fails at weak
coupling even for one lattice-scale corner.** The actual return, or another restriction of the tilts, has
to be used.

### 3. N38g

| Step | Status |
|---|---|
| The three face holonomies are independent Haar chords, so lambda has density prod exp(s tau)/Z(s) | verified |
| The row of the pinned conditional is D(x,.) F lambda / a_x, with **two** half-weights at y | verified; computed on the exact Z2 corner ring: defect 4 x 10^-16, against .53 with one half-weight |
| F is a mixture of the normalized rows p_z, with lambda-distance from 1 at most sqrt e | verified; computed on the same rings |
| Total variation chain, v <= 4/7 at e = 1/8, 3v² = 48/49 | verified |
| Reverse direction with its own profile | verified; computed: no violation in 52,800 informative pinned cases, largest diameter/v = .894 |
| Integral of (D(x,.) - 1)² dm = D²(x,x) - 1 <= e_2 | verified |
| (2) and the decimals at \|s\| = .3 | verified by hand: .1107/.889249 = .124487 < 1/8 |
| Omitted-spin estimate (3), and the mean and standard deviation errors | verified |
| Recovery at large \|s\| and fixed beta_t | verified |
| Registration: term ratio, remainder, tail bookkeeping | verified by reading; no acquisition exists to check |
| The alternative route with loss exp(6\|s\|) | read; not needed for the result |

**The condition e <= 1/8** is the statement that the second moment of p_x = D(x,.)/mu(x) under the true
normalized spatial Gibbs weight lambda is at most 9/8, uniformly in the row x. The normalization is
with respect to lambda in the mean, in the variance and in the convex mixture for F.

**No unconditional law is substituted.** The pin enters through F and through a_x. The common reference
F lambda in the total variation bound is itself pin dependent and is used only to compare two rows at the
same pin. The spectral step uses the true conditional marginals.

**The omitted-spin tail.** The result at |s| <= .3 does not use (3). It uses only e_2, which already
contains all spins. In (3) the omitted coefficients are squared, hence the d = 2 tail, as the registration
says.

**Margin.** With e_2 <= .044840972 and exact Z(s), the chain gives e <= .119560 and 3v² <= .911915 at
|s| = .3. It passes up to |s| = .318 on a grid of step .001 and fails at .319, so .30 is close to the limit
of this argument. The row with the smallest mean among the two central rows is x = - for s > 0. There the
exact mean is .948938, against the lower bound .944417 in the chain. The loss is in the variance bound.

**Growing coupling.** The criterion cannot hold at large isotropic coupling. Let beta_s = beta_t = beta,
let phi be the sum of the three half traces, and let psi_x(y) be the maximum over gauge frames of the sum of
the nine link terms. By Laplace's principle 1 + e is at least exp{beta[3 - phi(y*)] + o(beta)}, where y*
maximizes psi_x + phi. Take x with a small holonomy on one face. At the flat configuration the derivative
of psi_x toward x is positive, since the chord link carries part of the holonomy, while phi is stationary.
So y* is not flat, phi(y*) < 3, and e grows exponentially. The criterion serves bounded coupling, or large
beta_s at fixed beta_t. Failure of the criterion does not refute the comparison itself.

### 4. N38b, the part used by N38g

The unit-tensor contraction gives |f_s| <= product of the three chord dimensions for every spanning tree:
each contraction along a tree edge of dimension n multiplies the squared norm by 1/n, which cancels the
factor n in the normalization, and each chord costs sqrt n twice. This is **verified**. So are the
all-edge bound, the Markov normalization and the union bound for omitted labels. The bound covers the
diagonal of D², as N38g requires.

An independent directed computation in 60-bit fixed point gives

| Cap, stride | This review, upper | Published, upper | Difference |
|---|---:|---:|---|
| 5, d = 2 | .044850947 | .044866443 | exactly that of the two tail bounds |
| 7, d = 2 | .044840972 | - | - |
| 5, d = 1 | 1.473955143 | 1.646688340 | exactly that of the two tail bounds |
| 7, d = 1 | 1.198823319 | 1.203220927 | exactly that of the two tail bounds |

This review sums the tail with the Bessel ratios themselves rather than their factorial majorant. The exact
value D²(+,+) - 1 = .044757083 shows that the envelope is within .2 percent of the supremum. N38g may
therefore quote e_2 without the reservation.

**Not checked** in N38b: the other temporal couplings, the arbitrary-weight strides and the radial floor
of N38c. In N38d, the Bernstein floor .307147677 was not rederived; it is consistent with
D(+,-) = .497939.

## What the results say about the continuum

| Result | What it establishes | What it does not establish | Coupling growing with the cutoff |
|---|---|---|---|
| N40 | A volume-, period- and pin-uniform slice angle at stride d for the actual Wilson ring, beta_s <= 1/(267 d) | Any statement at weak bare coupling, on the isotropic line beyond beta = .0556, at a physical stride along a tuned sequence, or for a continuum limit | Does not survive. Only beta_t can grow, with beta_s proportional to 1/beta_t: a strong-coupling Hamiltonian limit at fixed spatial spacing |
| N38f | A lower bound on what one method can certify on one corner | Failure of the comparison for the Wilson action | Persists, and becomes exponentially stronger |
| N38g | The angle at one elementary step on one open three-face corner, beta_t = 2.3898, \|beta_s\| <= .30 | The isotropic point beta_s = beta_t = 2.3898, any larger graph, any physical size | The criterion fails exponentially at large isotropic beta. A three-face corner has fixed size in lattice units, so its physical size tends to zero |

The input that the program needs is YM-R552bp (1): the comparison with a fixed q < 1 at a fixed
**physical** stride, on a spatial torus of fixed physical size, along the isotropic sequence with
beta -> infinity, with vanishing defect on the returned time ranges. None of the reviewed results is of
this form, and none of the three notes claims it. No status in the claims ledger changes.

## Suggested changes (editorial; none is a condition of acceptance)

1. N40: add the arbitrary-period form with 1/534, or say in the Result that return arcs are on the d-step
   grid.
2. N40: state the residual norm 3/4 of the six-link character, and the limit beta >= .2167 beyond which no
   single-link total variation criterion can hold at d = 1.
3. N38f: quote the direct values above, which remove the dependence on the N38d ceiling.
4. N38g: replace "conditional on the earlier directed N38b bound" by a citation of the independent
   computation of e_2.

## Not done / not checked

- No SU(2) computation of the pinned angle itself. The finite-ring tests of the comparison and of the
  N38g criterion use Z2, where every quantity is available. They test the logic and not the SU(2) numbers.
- The central values and the quadrature use floating point with positive terms. The omitted-spin tail at cap
  nine is below 1.1 x 10^-4, and the margins are above .03. They are not interval certificates.
- The registered control that replaced two half-weights by one in the Z2 criterion had no detecting power,
  against the registered prediction. The identity test added in run 2 detects that error.
- The comparisons of N40 with YM-R552bg/bh/bi and CMV7h, and priority in the strong-coupling literature.
- YM-N38h was seen in the directory listing and not read.
- The asymptotic lattice spacing e^{-(3 pi²/11) beta} is the standard one-loop SU(2) relation, not
  rederived here.

## Comparison with the same-family reviews, added after the verdicts

The verdicts above were committed at 62e532f48. I then read 7d4e52ebf (N40 at 903c05e24 and N38f at c2d757dfe)
and dfb406906 (N38g). They accept the same statements, and no point is in conflict. Their correction of
the endpoint 1.429 is the one confirmed in section 2. Their objection to the word "invisible" in an earlier
N40 text is met by the residual component stated at 2a208e9e9.

Both list as unchecked the directed all-spin envelope and the N38d ceiling. This review computed the
first independently, reproduced the retained spin sum of the second, and gave the central kernel values
directly. The numerical constants, the exact finite tests of the slab lift and of the comparison, the
arbitrary-period form and the statements on growing coupling appear in neither.

## Questions for the strategist

The isotropic one-step corner comparison remains open, and N38f and N38g locate it. Is it worth further work?
At weak coupling a fixed corner has a gap of order one in lattice units, so even a positive answer would
carry no information on the infrared estimate. A useful next target would instead state the comparison for
multi-link blocks at the running coupling, with an influence measure for which gauge covariance does not
force large row sums.
