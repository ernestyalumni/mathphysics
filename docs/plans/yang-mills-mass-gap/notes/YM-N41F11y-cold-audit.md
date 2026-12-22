# YM-N41F11y. Cold audit of the paper chain behind YM-N41F11

**Reviewer:** claude-opus56-f11cold, a different model family from the authors.
**Object:** YM-N41F11 at 467b630dc with YM-N41, C0r, C0s, C0u at the same pin,
D1 at 6bd6d5b32, N38k at 303db3b75, the simplex design at 80690015b, the
verifier source at 2aebcdb31, and N38b, N38g, N38h, N35, N35C on master.
**Independence.** The verdicts below were committed before any same-family
review of this chain was opened. The acting PI audits the same chain
separately; no conclusion of that audit was known to me.

## Result

I found no error in the paper chain. Given the finite certificate (the three
cap-two inequalities u_K <= .074, ell_K <= .245, S_K <= .171 on all of
SU(2)^3), the stated conclusion follows for the open six-face graph at
beta_t = beta_s = 11949/5000: e_join < .20616 and

    (1+q) K_{1,b} - K_{2,b} <= q,   q = 1/2 and q = .49,

for every P >= 3, every pin b and every 2 <= t <= P-1.

Two remarks change how the statement should be read, not whether it is true.

1. **It is a one-step contraction.** The proof uses only K_2 >= 0. At t = 2 the
   ancestor X_0 is the pin, K_2 vanishes on centered functions, and the
   statement is exactly K_1 <= q/(1+q). For t > 2 it is weaker than that. The
   strongest form of what is proved is

       K_{1,b} <= e/(1-e)^2 < .3272   on centered functions, all b, t, P.   (1)

2. **The certificate is far from tight.** A search over ancestors at cap two
   finds the largest values u_K = .05369, ell_K = .08997, S_K = .09551 and the
   smallest M_K = .71094. The certified thresholds .074, .245, .171 and the
   floor .56 leave room of 27, 63, 44 and 21 percent.

| | Question | Verdict |
|---|---|---|
| A | N41 (9)-(10): graph, gauge, frames, normalization, mean | correct |
| B | N41 (16): ANOVA, singlet bound, denominators, unequal corners | correct |
| C | C0r (1)-(6) and the infinite tails | correct |
| D | C0s, C0u: norm propagation and all rational comparisons | correct |
| E | D1: rounding for the six moments at cap two | correct |
| F | Mean floor 14/25 | correct; the input can be replaced by a shorter one |
| G | N38k (1)-(5) and the use in N35 | correct |
| H | Eight charts, twelve simplex products | correct |
| I | Scope of the statement | correct with stated repairs of wording |

## Labels

- Verdicts A-I: **reviewed paper derivation**, conditional on the finite
  certificate, which this packet did not replay.
- Exact comparisons in `exact.txt`: **computed**, rational arithmetic with
  outward rounding, one program.
- Search values, joined ratios, ring spectra: **computed** in binary64. A
  search bounds a supremum from below only.

## A. The kernel (9)-(10)

1. *Geometry.* Put site 0 at the origin, 01 = +z, 02 = +x, 03 = +y, 04 = -x,
   05 = -y. The rim sites are x+z, y+z, x+y, -x+z, -y+z, -x-y. This is the
   union of the three coordinate faces at 0 in the octants (+,+,+) and
   (-,-,+). It has 12 sites, 17 links (5 radial, 12 rim) and 6 faces, and no
   further lattice link joins two of its sites. Radial paths have length one
   and rim paths length two.
2. *Gauge.* In the radial tree gauge the holonomy of the face (0ij) is x_ij up
   to orientation, so the slice weight h^2 is the product of six factors
   exp(beta_s tau(x_ij)). Integrating the frame of a bivalent site convolves
   two one-link kernels and gives p = k*k.
3. *Frames.* With g_1 = r and g_i = ghat_i r the rim factor becomes
   p(x_ij ghat_i (r y_ij r^-1)^-1 ghat_j^-1), and the five radial factors are
   k(ghat_0) and k(ghat_0 ghat_i^-1), i = 2,...,5. Hence ghat_0 = g has law k,
   ghat_i = n_i g with independent n_i of law k, and r is Haar and independent.
   After r is fixed, g is the only variable common to the two corners, and r
   acts on all six chords at once.
4. *Normalization.* Each y_ij occurs in one factor p, and p is a central
   probability density, so H_C integrates to one in y, and also in x.
5. *Mean.* lambda is invariant under simultaneous conjugation, so r drops out
   and mu(x) = E_g m_A(g) m_B(g). This is not M_A M_B; (16) uses the lower
   bound M_A M_B (1 - sqrt(u_A u_B)), which is correct.
6. *A test that sees the graph.* Integrating (10) on the diagonal gives

       int D(x,x) dx = E_{r,g} prod_C sum_{a,b,c} (alpha_a alpha_b alpha_c)^2
                       chi_a(r) chi_b(r) S_ac(gr) S_bc(gr),
       S_ac(h) = sum_{J in a x c} alpha_J chi_J(h),

   which expands into sum_n C(n) M0(n) M1(n) over the spin networks of N41
   section 4, with radial length one, rim length two and the shared label n_01.
   With rim labels at most one both sides are 1.6781965232990.

## B. The decomposition (16)

1. Of the sixteen products in E_g (1+eta_A+a_A+zeta_A)(1+eta_B+a_B+zeta_B)
   the eight with exactly one g-dependent factor vanish. The eight others are
   the ones in N41 6c. They fall into the constant, A alone, B alone, and mixed parts.
2. The diagonal conjugation preserves lambda_A x lambda_B and each of the four
   parts. It acts on a function of A alone as P_A. Orthogonality therefore
   survives the projection.
3. *Singlet bound.* For v = sum e_i x m_i in V_R x M_R and v' in the dual type,
   the singlet component is d^(-1/2) sum_i m_i x m'_i' up to signs, of norm at
   most d^(-1/2) |v| |v'|. The multiplicity spaces need no assumption. The
   center acts trivially, so d >= 3 off the invariants.
4. For the zeta term the bound is applied at each g, then Minkowski and
   Cauchy-Schwarz in g, then the sum over the orthogonal types. This gives J.
   In the axis terms |P_A E_g eta_B zeta_A| <= sqrt(u_B w_A^0).
5. No step uses x_A = x_B or a relation between their frames.
6. *Small cases* (`corner-joint.txt`). The joined ratio with the exact common
   rotation was computed for 105 pairs at cap one at the benchmark, 105 at
   beta_s = 0, and three at cap two. Pairs include flat and antipodal corners,
   (i,j,k), and random ancestors. The ratio e_join/(16) is at most .966. At
   beta_s = 0 with both corners flat, e_join = .09462 against .09796, so (16)
   is nearly attained there and has no slack to hide an omitted factor.

## C. C0r

1. *(1).* In Z_12 = Y_12^-1 g^-1, Z_13 = Y_13^-1 g^-1, Z_23 = g Y_23^-1 g^-1
   the arguments are x_12 Z_12 n_2^-1, x_13 Z_13 n_3^-1, x_23 n_2 Z_23 n_3^-1.
   So n_2 acts on the right index of Z_12 and the left index of Z_23, n_3 on
   the right indices of Z_13 and Z_23. The averages are sum_J alpha_J P_J on
   disjoint index pairs and commute. A translated character is maximally
   entangled between its two indices. The partial trace of P_J over the
   exclusive index is d_J/d_c times the identity by Schur. Both reduced
   operators are scalars, so the entanglement of the two ends of rim 23 is
   harmless and the squared norm is the product R(a,c) R(b,c).
2. *(2).* With an isometry J: V_m -> V_n x V_r the coefficient map is
   sqrt(d_n/d_m) J*(A x 1)J. Kadison's inequality and Tr_r JJ* = (d_m/d_n) 1
   give Hilbert-Schmidt norm at most one. chi_n attains it for all r at once.
   The bound holds for all matrix coefficients.
3. *Test* (`corner-norms-direct.txt`). For all 125 label triples up to 4, at two
   random (x,g), (1) holds to 4e-13 relative, with frame averages by quadrature.
   This includes a = c = 1, J = 0. The 25 operator norms agree with G_nm to 1e-13.
4. *(3)-(6)* are the Gram bound on label pairs. For Haar reference G is the
   identity and B_TL = 0.
5. *Sums and tails.* With labels to 7 and the remainder bounded by
   3 tau sigma^2, tau = sum_{n>7} d_n^2 alpha_n^2, sigma = sum d_n^2 alpha_n^2
   (at most 1.84e-7),

       sqrt(B_TT) <= .002077960 < .002078,   m_T <= .000423787 < .000424.

   At 20 rows the distance between caps 2 and 4 reaches .001732, and the
   difference of the means .000349. The bounds hold and are nearly sharp.

## D. C0s and C0u

1. For a sum T = sum w_i^(1/2) P_i of ANOVA components,
   ||T H||/M <= (M_K/M) ||T H_K||/M_K + max(w)^(1/2) h/M. With M >= L and
   M_K <= M + m this is C0s (1). The true mean is in the denominator
   throughout; M_K > 0 is needed and holds. For u only E_Y(H-H_K) enters.
2. The identities ell = (.6V+.4V0-Z)/M^2 and
   S = (1.75U0+.85V0+.15V-Z)/M^2 - 1.75 were checked as linear forms, as were
   the weights (2.75,.15,1,.15) from 2a + ell/4 with lambda = 1/4, U = .075.
3. Propagated values, exact arithmetic:

   | | from | propagated | stated |
   |---|---|---|---|
   | u | .074 | .074525237 | .075 |
   | ell | .245 | .249061364 | .25 |
   | S | .171 | .176392583070 | .176393 |

   The last margin is 4.2e-7, but only against a printed decimal. The
   conclusion needs S < 1369/7680 = .178255 for q = 1/2 and S < .17700 for
   q = .49. The real margins are 1.9e-3 and 6.1e-4.
4. e_join < 176393/855625 = .206157; e/(1-3e+e^2) = 150926260625/310429849199
   = .48618 < .49; at 5/24 it is 120/241.

## E. D1

1. Variables that are perturbed: M 6 (g, two n, three Y); Z 11 (one g, four n,
   six Y); U and U0 9 (two g, four n, three Y); V and V0 8. The common rotation
   in U0, V0 is Haar and is not perturbed. The maximum is 11, as stated.
2. Degrees: n_i 2K, Y at most 2K, g at most 4K per replica and 8K for one g in
   two replicas. At K = 2 this is 16, below the 40 used. In fact 4K is enough:
   the substitution Y -> g^-1 Y g removes g from rim 23, and leaves degree 2K
   per replica in M, Z, V, V0. So the archived table to index 8 suffices.
3. Constants: sum d_n^2 alpha_n^2 <= 2.2908 < 5/2; sum_{1}^{40} d_n^2 = 23820
   < 155^2; epsilon_1 = 1.0435e-14 < 2e-14.
4. The hypothesis 0 <= alpha_n - a_n <= 2e-20 holds for the archived grid
   table, indices 1 to 8, against my own directed series.
5. The signed tests charge epsilon, 2 epsilon and 3.75 epsilon, which are the
   sums of the absolute weights. M - epsilon > 0 is used and holds.

## F. The mean floor

1. Same quantity. The mean of the open row equals that of the closed corner,
   since lambda is conjugation invariant. The table uses temporal coupling
   11949/5000 with lengths (1,1,1,2,2,2) and one-slice weight h^2 on three
   chords. Line 50 is the entry at spatial coupling 11949/5000. The `global`
   row bounds every feature by its supremum, so it holds for all ancestors.
2. Independent value. With phi_s(1)^2 = prod d_e {6j}^2 and the spanning-tree
   bound for sup|phi_s|, the departure from one over the 46 nonconstant labels
   up to 2 is .430005789. The table gives mean_lo + delta = .569994211, equal to
   one minus this number to 1e-9. No Gram table was used.
3. The labels with rims at most 2 and a radial label 3 or 4 cost .000616, and
   rims above 2 cost m_T. Hence

       M >= .56895 > 14/25                                            (2)

   without the N39d Gram table and the N38h tail. I suggest citing (2).

## G. The diameter lemma and its use

1. (1): r_x = <u_x, h - r_x w>, then Cauchy-Schwarz. The difference of the
   roots of the common quadratic bounds the difference of two rows. The
   discriminant step is correct.
2. (2): the identity for ||h||^2, the bound z_A <= e - delta^2/(1-b), the
   monotonicity in delta, and the two-valued extremal were rederived. A random
   search attains (2) at four values of e. It attains (4) at e = .02 and .1, so
   (4) cannot be improved there without more information on F and p_x.
3. *Return profile.* Given b and X_{t-1} = x, the density of X_t is
   proportional to D(x,y) h(y)^2 F(y), F(y) = int D(y,z) pi(dz). One half-weight
   comes from the queried step and one from the return arc. For t = P-1, pi is
   a point mass at b. Under lambda, F/int F is the mixture of the rows p_z with
   weights mu(z) pi(dz), by symmetry of D. So ||F-1||^2 <= e.
4. *Reverse direction.* Given X_t = y the density of X_{t-1} is proportional to
   D(y,x) h(x)^2 F'(x), F' from the arc from b. It needs t - 1 >= 1; for t = 2
   it is a point mass. P = 3, t = 2 has point masses on both sides.
5. *Gauge-variant tests.* The transfer is invariant under gauge transformations
   of either argument. For f = fbar + f', fbar the gauge average, K_j f' = 0 and
   ||f'||^2 enters D_1 and D_2 equally. The inequality for fbar implies it for f.
6. *Oscillation to operator.* K_1 has a continuous kernel on a compact space
   and strictly positive marginals. An eigenfunction with nonzero eigenvalue is
   continuous, and osc(K_1 f) <= v^2 osc(f) bounds the eigenvalue. K_1 and K_2
   preserve constants and the centered space.
7. *Ring* (`ring.txt`). One plaquette on class angles, P = 3,...,6, all t and 26
   pins, five coupling sets with e from .009 to .345. Row diameters, K_1 and
   (1+q)K_1 - K_2 obey the bounds in all 1300 cases.

## H. Charts

1. Conjugation is a proper rotation of the three vector parts. The first
   vector goes to the half-line x >= 0, the second to the half-plane y >= 0 of
   the xy-plane, and the third is free, so both signs of the triple product
   occur. The dot products and 8svh of the verifier are the right invariants.
2. If the first vector is zero, the axis is free and is fixed by the second. If
   the first two are parallel, v = 0. A central element is the origin of its
   chart. Scalar part zero lies on the boundary |t| = 1 of both charts. All are
   in the closed domain, and the parameter box contains the unit ball.
3. The order simplices are the 1 x 2 x 6 closed Kuhn simplices. On 240000
   ancestors in twelve classes, eleven of them degenerate, the map reproduced
   the seven invariants to 2e-13 and met all twelve products.
4. The six moments are fitted by the 1359 invariant monomials of degree at most
   four in each quaternion with error 6e-14 at 40 further points. This confirms
   the degree and invariance that the cover assumes.

## I. Scope, and repairs of wording

1. State the equivalence with K_1 <= q/(1+q) at t = 2 and record (1). As
   written, "(1+q)K1 - K2 <= q" suggests a use of the second step. There is none.
2. "The N38k diameter lemma gives q >= e/(1-3e+e^2)" should read "gives the
   comparison for every q >= e/(1-3e+e^2)".
3. Say that some contraction holds on every finite graph at every coupling,
   because the kernel is continuous and positive. The content is the constant,
   uniform in pin, time and period. For scale, the electric plaquette mode has
   factor alpha_1^4 = .0586 per step, against v = .572 here.
4. The Result and Labels sections of YM-N41 still say that the two-corner sign
   is open. They should point to F11 once it is accepted.
5. The remaining-scope paragraph of F11 is accurate. In particular e refers to
   one graph; nothing bounds e when corners are added, and the N38k threshold
   e <= (5-sqrt 21)/2 will fail for a product of enough independent corners,
   since (1+e)^n - 1 grows with n.

## Evidence

Programs `ym_n41f11y_corner.rs`, `ym_n41f11y_exact.rs`, `ym_n41f11y_ring.rs` in
`Rust/exact-transfer/examples`, run as `cargo run --release --example NAME`
with the arguments norms, direct, search, high, `joint 1 105`, `joint 2 3` for
the first. Registration, committed first, and outputs are in
`ledger/evidence/YM-N41F11y/`.

The row engine was compared with the definition of H_C by direct sums over
frames, chords and rotations at a random ancestor: the six moments at cap one
agree to 2e-14.

Two defects of my own programs were found and repaired. The first engine used a
matrix convention that reverses quaternion products; the direct comparison
showed a difference of 2e-4. My first tail for the mean floor was a separable
majorant equal to 7.6; it was replaced by m_T. No registered bound or decision
rule was changed.

## Not done / not checked

- The finite certificate itself: the modular moment tables, the CRT
  reconstruction, the F1b map and the 2590 leaves were not replayed. I read the
  verifier source for the chart, the signed polynomials, the split and the
  control formula, and found them consistent with the paper.
- The search does not certify the suprema.
- C0s section 3 (fourth moments) and D1 section 3 (joined moments) are not used
  by F11 and were not audited. The same holds for C0r section 4.
- N38b and N39d were read only where F11 depends on them.

## Questions for the strategist

If a smaller q is useful, the present weights with a certified S_K <= .10 would
give S < .1041, e_join < .1217 and q = .19. The search suggests that this cover
passes. It would not change the scope.

## Addendum, after the verdicts were committed

The verdicts above are unchanged since commit 2ff1dd003. The six same-family
reviews (1d87f0f87, 9efd14705, 5667fc5f7, d3b068db6, 1e01e3170, 0428adcd0) were
then opened. All accept. I found no disagreement in the mathematics. The
differences are these.

1. *Tail constants.* 1e01e3170 quotes .002077777 and .000423602 for h and m_T;
   I have .002077960 and .000423787. My values are larger by 1.84e-7, which is
   my cruder remainder beyond label 7. Both are below .002078 and .000424.
2. *S margin.* d3b068db6 has the integer difference that corresponds to 4.169e-7.
   This is my value.
3. *Degree in g.* 5667fc5f7 counts 8K = 16, correctly as an upper bound. The
   substitution in E2 shows that 4K = 8 is enough for the six moments.
4. *t = 2.* d3b068db6 notes that K_2 may come from a deterministic ancestor. No
   review says that the comparison is then the one-step contraction itself, or
   that the proof does not use the second step. Repair I1 stands.
5. *Mean floor.* All reviews inherit .56 from the N38h table. The value .56895
   of section F is a derivation that does not use it.
6. *Numerical size.* No review records how far the thresholds are from the
   largest values found by a search.
7. 0428adcd0 concerns another allocation (C0t), which F11 does not use.

*Archived fixture.* The cap-two moments at the ancestor
(1,2,2,4)/5, (2,1,-4,2)/5, (2,-4,2,1)/5 (file with SHA-256 beginning 6120ac80,
the digest required by the verifier) were compared with `corner-high.txt`,
which was computed and committed before. The mean 1.112726395 and the seven
ratios .0216413, .0022331, .0276934, .0139100, .0818380, .0721761, .0340592
agree to all printed digits. The triple product is -18/25 there, so the
orientation is tested as well.

*Coverage of YM-N41.* The verdicts concern (9), (10) and (16) and the moment
identities of section 6c. Equations (1)-(8) and (11)-(15), the two-face result,
and the lower controls of section 6d are not used by F11 and were not audited.
