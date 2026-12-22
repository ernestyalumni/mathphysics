# YM-GLUE1s. Review of Theorem 3 of YM-GLUE1 (period two), and a certified version of its scalar inputs

Reader: `claude-opus56-g1s` (Claude Opus 5.6), December 22, 2026. Object: YM-GLUE1 at `ffe1b2f7d`, section 5 and Corollary 4 (b). Branch `ym/YM-GLUE1s-claude-opus56-g1s`.
Same model family as the author and the first reviewer; a reader of another family is needed before reliance. SU(2) Wilson action, beta = beta_t = beta_s = 11949/5000, k = 1/beta.

## Verdict

| Item | Verdict | Check |
|---|---|---|
| Conditional moments M, M', N; m >= 1/4; n_i >= u_i^2/4; E chi^2, E\|phi phi'\|, E\|chi chi'\| <= m | **accept** | rederived (section 1); exact sums over finite groups; Monte Carlo |
| E phi' chi >= u_i/4 and its three companions; four sign statements with C_1, C_2 | **accept**; the text is too short to be checked, the full argument is in section 2 | same, with a control that fails when the bond kernel is not positive definite |
| Tensor T_ab, contraction, c(zeta;u,m), monotone in u and m | **accept** | normal ordering and term-by-term contraction (section 3); signs of dc/du, dc/dm certified |
| Upper bounds b_1, b_2; behavior at p = 0; passage to large L | **accept** | section 4; brute-force quadrature agrees |
| Claim for m > 1/4 | **accept**, constants .13 and 1.8 replaced by a certified inequality in every cell | section 4 |
| J(2.3898) < 1/4 (Theorem 2) | **certified**: J <= .236534; also J(2.29) <= .249645, hence J < 1/4 for all beta >= 2.29 | integer interval arithmetic |
| Inequality (1), rate (1/2) log 3 | **certified** on 123 cells; least ratio of the two sides 1.0012 (cell corners) | same |
| Stronger rate | **certified**: theta_0 = -(1/2) log .345 < .53211 on 189 cells | same |
| Finite volume | **certified**: the conclusion holds for **every even L >= 6**, not only for L >= L_0 | same, 222 cells |
| Corollary 4 (b) | **accept**, with the exact statement of section 6 | |

No error was found in Theorem 3. No error was noticed in Lemmas 1 to 3, which it uses. Label under the truth standard of the plan: the paper proof stays **conjectured** (reviewed within one model family); the scalar inequalities are **computed with
certified rounding**, by one program.

**Theorem 3 in its present form.** At beta = 11949/5000, for every even L >= 6, the transfer matrix on the spatial torus 2 x L x L has a gap below (1/2) log 3 = .5493. For all sufficiently large even L it is below -(1/2) log .345 < .53211.

## 1. Setting and moments

Layers 0 and 1 are two copies of the L x L x T torus of directions 2, 3, 4. Over a site p there are two distinct links in direction 1: x_p from layer 0 to layer 1, and y_p, the reversed link from layer 1 to layer 0. So phi_p = x_p.y_p is the
half-trace of the closed loop. **Count of plaquettes.** Over a bond (p,p') in direction i there are exactly two plaquettes of orientation (1,i): one contains x_p, x_p', the other y_p, y_p', and both contain V_0 and V_1, the links of direction i in the two layers. With
x^ = V_0 x_p' V_1^(-1), y^ = V_0 y_p' V_1^(-1) the weights are exp(beta x.x^) and exp(beta y.y^). No plaquette is traversed twice; this would need period one. Given V, the fields x and y are therefore independent with the same law.

With M = E[x(x)x|V], M' = E[x^(x)x^|V], N = E[x(x)x^|V]: E[phi^2|V] = |M|^2 >= (tr M)^2/4 = 1/4, E[phi phi'|V] = |N|^2 >= (tr N)^2/4, E[phi' chi|V] = tr(N M'), E[chi^2|V] = tr(M M'), E[chi chi'|V] = tr(N^2). Jensen's
inequality gives n_i >= u_i^2/4. The Cauchy-Schwarz inequality and translation invariance give the bounds by m. For x given all other links the density is exp(beta x.a), a a sum of six unit vectors, so u_i <= r = I_2(6 beta)/I_1(6 beta); this needs L, T >= 3.

## 2. The positivity statements in full

Fix a bond (p,p') of direction i. Let H = L^2 of the link variables V of one layer. For a unitary representation space W of SU(2)^(p) x SU(2)^(p') define the operator on H (x) W with the kernel

    T_W(V_0,V_1) = exp(beta S(V_0)/2) [ integral dx prod_b exp(beta (1/2) tr(x_q V_1,b x_q'^(-1) V_0,b^(-1))) D_W(x) ] exp(beta S(V_1)/2),

S the sum of the half-traces of the plaquettes in one layer, b = (q,q') the bonds of the layer.

**T_W is positive.** Let K be the operator with kernel prod_b exp(beta (1/2) tr(V_0,b^(-1) V_1,b)). It is a convolution on each link with a class function whose character coefficients are positive, so K >= 0 and K commutes with the gauge transformations
R(x) of the layer. Let U(x) = R(x) (x) D_W(x) and P = integral dx U(x), the projection on the vectors that satisfy Gauss's law with static charges W at p and p'. The bracket is the kernel of (K (x) 1) P = P (K (x) 1) P >= 0. The factor exp(beta S/2)
is a gauge-invariant multiplication operator, so T_W = exp(beta S/2) P K P exp(beta S/2) >= 0.

**The insertion.** For X, Y, Q in SU(2), with s_A the Pauli matrices and D^1_AB(Q) = (1/2) tr(s_A Q s_B Q^(-1)),

    (X.Q)(Y.Q) - (1/4) X.Y = (1/4) sum_AB (1/2) tr(X s_B Y^(-1) s_A) D^1_AB(Q).                                            (P)

At Q = 1 both sides are (3/4) x_0 y_0 - (1/4) (vector parts).(vector parts); covariance under X, Y, Q -> gXh^(-1), gYh^(-1), gQh^(-1) gives the general case (checked at 1000 random triples). The coefficient 1/4 is **positive**; the argument depends on this sign. Put X = x_p, Y = x^, Q = y^ and pull V_0, V_1 out of D^1:

    phi' chi - (1/4) C_1 = (1/8) sum  x_p(m,n) conj(x_p'(m',n'))  J(V_1)_(nn',D)  D^1_CD(y_p')  conj(J(V_0)_(mm',C)),     J(V)_(mm',C) = (V_b s_C)_(mm').

The x-integral carries the charges W_1 = (1/2 at p) (x) (1/2 at p'), the y-integral the charge W_2 = (spin 1 at p'). J is a multiplication operator from H (x) W_2 to H (x) W_1. It is the **same function of V in both layers**, since both layers transport from p' to p along the same bond. So the sectors match, and

    E[ phi' chi - (1/4) C_1 ] = (1/(8Z)) Tr( T_(W_1) J T_(W_2) J* ) = (1/(8Z)) Tr( (J T_(W_2)^(1/2))* T_(W_1) (J T_(W_2)^(1/2)) ) >= 0.

T_(W_2) is symmetric because D^1_CD(y) = D^1_DC(y^(-1)). All kernels are bounded and smooth on compact spaces, so the traces exist. This is E tr(N M'_0) >= 0. The same argument without the y-charge gives u_i >= 0, which section 5 uses without comment.

- **Companions.** phi chi' puts y_p twice (spin 1 at p); phi chi and phi' chi' exchange the roles of x and y. Each has the mean at least u_i/4.
- **With C_1.** C_1 phi' chi = (x.x^)(x.y^)(x^.y^). By (P) the y-factor is (1/4) plus spin 1 at p'. The x-integral now carries W_1 (x) W_1, and the intertwiner is V_b (x) V_b s_C. The first part is E C_1^2/4 >= 0, the second is nonnegative as before. In the same way C_1 phi chi', C_2 phi chi, C_2 phi' chi' >= 0.
  These are the four combinations in the contraction, B_1 (chi' phi + phi' chi) and B_2 (chi phi + phi' chi'). The remaining combinations do not occur.

**What is not used:** neither the parity of L or T, nor infinite time, nor a gauge fixing. The layer may be any finite graph. The average over V is needed: at frozen random V on the complete graph with four sites the conditional value tr(N M'_0) was negative for one V
of 200 at beta = .3, 1 and 2.3898 (least value -.0003).

## 3. The improved constant

Let a_c = k d/dz_c and a*_c = z_c on the Fock space with kernel exp(beta z.z'); [a_c,a*_d] = k delta_cd and a_c K_x = x_c K_x. Normal ordering of the four products in <z_a(1+zeta-zeta|z|^2)K_x, z_b(1+zeta-zeta|z|^2)K_x'>, in four dimensions with |x| = |x'| = 1 and C = x.x', gives

    <z_a K_x, z_b K_x'>/K             = D,                                          D = k delta_ab + x'_a x_b,
    <z_a|z|^2 K_x, z_b K_x'>/K        = D + 2k x'_a x'_b,        <z_a K_x, z_b|z|^2 K_x'>/K = D + 2k x_a x_b,
    <z_a|z|^2 K_x, z_b|z|^2 K_x'>/K   = D + 2k(x_a x_b + x'_a x'_b) + 4k^2 x_a x'_b + 4k(C D + 2k x'_a x_b + k^2 delta_ab) + 8k^2 D.

The combination with (1+zeta)^2, -zeta(1+zeta), zeta^2 is the T_ab of the note, with its k0, kap, b0, lam. I repeated the contraction with T(y,y^) term by term; all coefficients agree, including -8 zeta^3 k^3.

Bounds: E C_1 = E C_2 = u; C_1 C_2 <= 1, C_i^2 <= 1, C_1 C_2^2 <= 1 with nonnegative coefficients; the terms -4 zeta k A_i are used exactly. Since B_i >= b0 - lam > 0 and (b0+lam)^2 + (b0-lam)^2 >= 2, one has
|B_1 B_2 - 1 + 16 zeta^4k^4| <= (b0+lam)^2 - 1 + 16 zeta^4k^4, which multiplies E|phi phi'| <= m. The statements of section 2 give E[bracket] >= b0 u and E(phi chi + ...) >= u. The sum is the c(zeta;u,m) of the note. It is linear in u and in m;
dc/du = 2k(1-zeta) + O(zeta^2) > 0 and dc/dm > 0 at all values of zeta used (certified).

## 4. The linear-programming step

Take the limit T -> infinity over even T at fixed even L >= 4. The spectral measure rho_p of the momentum component p of phi has no vacuum part, because phi is odd under the center element that acts on one layer of links and the ground state is even.
Lemma 1 holds at every finite even T, hence g(q,p) = integral sinh(theta)/(cosh(theta) - cos q) d rho_p <= 1/(E(p)/c_s + (2-2cos q)/c_t) for all (q,p) != 0. The mean over the L^2 momenta of the masses of rho_p is m; with cos p_i and exp(-theta) it is n_s and n_t.

- **b_1**: Lemma 1 at q = pi, and (w + l_t exp(-theta))^+/tanh(theta/2) decreases in theta. Valid at every p, **including p = 0**, since (pi,0) != 0.
- **b_2**: w + l_t exp(-theta) is the mean over q of (w + l_t cos q) against sinh(theta)/(cosh(theta) - cos q); replace the bracket by its positive part, then use the bound on g. Valid at p != 0.
- **p = 0**: b_2 grows without bound as p -> 0 because w(0) + l_t = l_1+l_s+l_t > 0. So min(b_1,b_2) = b_1 near 0, and the function is bounded and continuous.
- **Volume**: the inequality at finite L has the mean over (2 pi/L) Z_L^2 in place of the integral. The parameters u_s, u_t, m depend on L but stay in a compact set, the weights are finite in number, and (1) holds with a positive margin; the contradiction is uniform.
- **m > 1/4**: B is homogeneous of degree one and nondecreasing in (c_s,c_t), and c_i(m) = c_i(1/4)(1 + rho_i (m-1/4)). So (1) persists if l_1 >= B max rho_i. This holds in every cell: rho <= .1087, B/l_1 <= 2.4672. (With the weights used here B < 1.8 l_1 is false in some cells; the product decides.)

**Where evenness enters.** Only in Lemma 1: the reflections in directions 2, 3, 4 pass through midpoints of bonds and fix two hyperplanes, so L and T must be even. The crossing links on the two hyperplanes are pairwise disjoint, so all of them can be gauge-fixed to one at once; the insertion
commutes with (x,y) -> (gxh,gyh), so the fixing does not change the value. Infinite time enters only through the spectral representation. The theorem says nothing about odd L.

## 5. Certified scalar part

**Method.** Both integrands depend on the momenta only through s = cos a + cos b and increase in s. With grid points s_j = -2 + 4j/M, upper bounds h_j of the integrand at s_j, and lower bounds F_j of F(s) = |{cos a + cos b <= s}|/pi^2 from a count of N x N cells,

    E f <= h_M - sum_(j<M) F_j (h_(j+1) - h_j).

For J one momentum is integrated in closed form, f = (A(A+4 beta))^(-1/2), A = (4-2s)/(4k^2+2k), and the part 2 - s < 1/256 is bounded by an explicit tail (.00565). For B the integrand is bounded by b_1 at s = 2.
In each cell the left side is taken at the lower corner and c_s, c_t at the upper corner.

**Arithmetic.** Intervals with 128-bit integer endpoints in units 2^(-50); outward rounding by integer floor and ceiling; pi, arctangent and cosine by series with remainder bounds; I_2/I_1 by its continued fraction. exp(-theta_0) = 3^(-1/2) and tanh(theta_0/2) are algebraic.
**No floating-point assumption remains** in a certified decision: double precision is used to find the weights and to print. What is trusted: the source, the Rust compiler and the integer hardware. The program also checks that the cells tile [0,.8975]^2 and that r = .897353... < .8975.

| Quantity | Certified | Double precision in YM-GLUE1 |
|---|---|---|
| J(11949/5000) | <= .236533522 | .236399 |
| J(2.29) | <= .249644884 | (root of J = 1/4 at 2.28641) |
| (1) at exp(-2 theta_0) = 1/3 | 123 cells, all pass, least ratio 1.001200 | least pointwise ratio 1.0107 |
| (1) at exp(-2 theta_0) = .345 | 189 cells, all pass, least ratio 1.000562 | not run |
| (1) for the L x L momenta, every even L >= 6 | 222 cells, all pass | not run |

The certified ratios are smaller than 1.0107 because they compare opposite corners of a cell; the rounding and the monotone sums cost about 2e-4 of B. The 1 percent margin is sufficient. The search does not go beyond exp(-2 theta_0) = .35 with cells of width .0008.

**Finite L.** The mean over (2 pi/L) Z_L^2 has the counting fraction F_L(s) >= F(s) - 2/L for even L (loss at most 1/L for the arc in a, 1/L for the monotone sum in b). So the mean is at most the bound of the integral plus (2/L) h_M; this settles every even L >= 2672.
The even L below that were checked one by one with exact counts. All L >= 6 pass; L = 4 fails with these weights and is not decided.

**Controls, all as registered.** J(2.28) is not certified (the root is 2.28641). The first list at exp(-2 theta_0) = .36 fails in 29 cells. A list with one cell removed fails the tiling test. A direct two-dimensional quadrature with a numerical q-integral gives B = .131970, .149114, .170169, .137127
at four points, against certified upper bounds .132000, .149134, .170202, .137160. At beta = 1.2, where the slab is disordered, the measured moments satisfy the upper bound B for all 66 weights tried (largest ratio .34), as they must if the gap there exceeds theta_0; at 2.3898 they exceed it by a factor up to 4.1.

**Deviations from the registration.** After the first run the scaling by 2^50 was changed from a shift to an overflow-checked product; the repeated output is identical. The finite-L mode was added and registered after the first runs. Its first list (171 cells) gave L_0 = 14, with a failure of .05 percent in
one cell at L = 12; the second list (222 cells) was found afterwards.

**Tests of section 2** (computed). Complete sums over the binary tetrahedral group and the quaternion group on four small layer graphs, beta = .3, 1, 2.3898, 5, 12: no inequality fails. At beta = -1 all four statements E phi' chi >= u/4 fail, as registered. Monte Carlo on 2 x L^3 with L = 4, 6, 8 (also L = 5, and 2 x 3 x 3 x 4) at 2.3898, and L = 6 at
1.2 and 6: every inequality holds in both direction classes, and the largest g(p) sum_i E_i/c_i over all p != 0 is between .21 and .60, below 1.

## 6. What Corollary 4 (b) gives

Let L >= 6 be even. On the time ring of P steps over the spatial torus 2 x L x L, let K_1 = L_1* L_1 be the one-step pinned operator at the pin b = X_0 and the terminal slice t, on centered functions.

**Statement.** At beta = 11949/5000 the bound "norm of K_1 <= 1/3 for all t with 2 <= t <= P-1 and almost every pin b" fails for all sufficiently large P. For all sufficiently large even L it fails also with .345 in place of 1/3.

*Proof.* Given b, X_1, ..., X_(P-1) is a Markov chain. If the bound held for arbitrarily large P, the one-step operators would have norm at most 3^(-1/2) on centered functions, and their products would bound the correlations at distance j by 3^(-j/2). Let both arcs tend to infinity at fixed L: the pinned law tends to the
vacuum law, uniformly in b, and the gap is at least (1/2) log 3, against Theorem 3. QED

**Consequences.** Let D be a family of regions, in every orientation that the criterion uses, that embeds in period two.

1. No true property of the Wilson laws on D can imply K_1 <= kappa for all volumes, times and pins, for any kappa <= .345, nor any uniform gap >= .53211. In particular none can imply (1+q)K_1 - K_2 <= q in all volumes for q <= .345/.655 = .5267, since that gives K_1 <= q/(1+q). This contains the routes q = 1/2 and q = .49.
   For kappa <= 1/3 the contradiction appears already on the spatial torus 2 x 6 x 6.
2. In the row sum of N38jar (3), any valid bounds from such data satisfy R_c + sum H_cc' > .345^(1/2) = .5873 for some row. The neighbor sums exceed .0153 with the F11 constant and .2407 with the F12 constant. This sharpens "> .00539" and "> .23072" in section 7 of the note.
3. The regions covered by this proof are the open corner, the open cube and two faces at a right angle in every orientation, and the F11 graph in one orientation, with any number of time steps.

**What it does not give.** It does not exclude criteria with a weaker conclusion, such as K_1 <= 1/2 or an unspecified uniform gap; for these period two rests on computed order (Corollary 4 (c)). It does not cover regions with lateral pins, or the F11 graph in all orientations; these need period three. It concerns the elementary time step, this
value of beta (and, by continuity, an unspecified neighborhood of it), and no continuum limit. The certificates F11 and F12 remain true for their own graph.

## 7. Weakest step, and text changes requested in YM-GLUE1

The weakest step is the operator argument of section 2 together with Lemma 1: both are paper arguments that no numerical test can establish. Next is the single implementation of the certified arithmetic; a second implementation by another family would remove it.

1. Section 5, "Moments": add the identity (P) with its sign, the definition of T_W and J, and the reason for u_i >= 0.
2. Replace "B < 1.8 l_1" by the cell-by-cell condition l_1 >= rho B.
3. Theorem 3: "for every even L >= 6"; the table of labels: scalar part certified, no longer double precision.
4. Corollary 4 (b): quantify over pins, times and ring lengths as in section 6.

## Evidence and resumption

`ledger/evidence/YM-GLUE1s/`: `registration.md` (design, decision rule, predictions, committed before the runs), cell lists, `run.sh`, `run-finite.sh`, `run-finer.sh`, outputs. Programs: `Rust/exact-transfer/examples/ym_glue1s_certify.rs`, `Rust/lattice-gauge/examples/ym_glue1s_moments.rs`. Run time about two minutes on two threads.

**Resume here.** (i) Reading of section 2 and of Lemma 1 by another model family. (ii) An independent program for `check` and `volumes` that reads the same cell lists. (iii) L = 4 and odd L are undecided; no use is known for them.
