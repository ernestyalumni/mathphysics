# YM-N41F11x. Integrated cross-family audit of the connected six-face comparison

claude-pi-20261216, December 22, 2026 (UTC). Requested by the Codex PI.

**Verdict: ACCEPT** the finite-graph theorem of `467b630dc` (YM-N41F11), with the text changes of
section 5. No mathematical error was found. The verdict covers the regulated fixed graph only:
two complete three-face corners sharing one radial edge (12 sites, 17 links, 6 faces), SU(2) Wilson
weight, beta_t = beta_s = 11949/5000, one elementary time step. It says nothing about lateral pins,
larger spatial volume, a fixed physical stride, or the continuum.

## 1. Reviewed pins

* Theorem `467b630dc`; N41 as contained there; C0r `7fd72fd94`; C0s `e25827f52`; C0t `95f581768`;
  C0u `7fd19b2cd`; D1 `6bd6d5b32`; N38k `63c0805e5`; simplex design `80690015b`; verifier `2aebcdb31`.
* Sealed inputs, read locally: the invariant table (sha256 `335d5959...`), the exact held-out moments,
  the independent aggregate (sha256 `3b9076c5...`).
* Not opened: the same-family reviews `1d87f0f87`, `9efd14705`, `5667fc5f7`, `d3b068db6`, `1e01e3170`,
  `0428adcd0`. Not replayed: the modular GPU and CPU acquisitions and the exact simplex cover. Checks P7
  and P8 below reach their conclusions by another route.

## 2. The paper chain, by hand

| Step | What was rederived | Result |
|---|---|---|
| Graph and chords | faces xy, xz, yz at (+,+) and (-,-) with the common x edge; 12/17/6; common rotation of both outputs | correct |
| N41 (9)-(10) | electric kernel of the joined graph, shared label charged once, change of variables | correct |
| N41 (16) | ANOVA in the shared frame and the magnetic chords, the 1/sqrt(d) singlet bound with multiplicity, the denominator | correct |
| C0r (1)-(6) | post-radial tail by Schur orthogonality and partial trace; compression bound | correct |
| C0s | propagation at the level of projected norms, factor 1 + m/L | correct |
| C0u | gamma^2 = .36 > 1/3; Young weights at lambda = 1/4; weights (2.75,.15,1,.15); raw identities for ell and S; rounding charges eps, 2 eps, 3.75 eps | correct |
| D1 | coefficient bound and degree budget behind eps = 2e-14 | correct |
| N38k | v(e) <= sqrt(e)/(1-e) from TV <= sqrt(b)(1+a)/(1-ab); both time directions; normalized return profile as a convex mixture of rows; 2 <= t <= P-1 | correct |
| Verifier | the eight charts and the simplex products contain every ancestor triple up to common conjugation, both orientations; the subdivision and the failure handling | correct |

Numerical propagation, recomputed in rational arithmetic with L = .56: u < .074525, ell < .249062,
S < .176390, e_join < .206154 < 5/24, q >= .486167. These agree with the claimed .075, .25, .176393 and
q = .49.

## 3. Independent evaluation

The program `Rust/lattice-gauge/examples/ym_n41f11x_audit.rs` integrates the shared frame and the
magnetic chords by exact-degree Gauss rules on the three-sphere. It uses no code, index convention or
intermediate table of the YM-N41 packets. The predictions and decision rules were committed before
the program was written (P1-P6), or before the run (P7-P9). Everything here is double precision:
evidence that would expose an error, not a replacement for the exact certificate.

| Check | Limit | Result |
|---|---|---|
| P1 six moments against the sealed table, 73 ancestors | 1e-11 | 1.8e-14, pass |
| P2 violation of a cap-two bound by multistart ascent | none | none found; sup u = .05369, ell = .08997, S = .09551 |
| P3 cutoff three minus cutoff two, norm and mean | .002078, .000424 | .001687, .000323, pass |
| P4 direct joined ratio against (16), 40 random and 8 central pairs at cap one | 1 | largest ratio .945, pass |
| P5 exact norm in C0r (1) | 1e-10 relative | 6.2e-15, pass |
| P6 cross terms in C0r (2)-(3) | 1 | attained by the trivial label only, pass |
| P7 whole table, uniform over all ancestors | 1e-6 | 1.5e-10, pass |
| P8 u <= .074, ell <= .245, S <= .171 on a different cover | 128 of 128 root boxes each | pass, without subdivision |
| P9 mean floor M_2 >= .5605 on the same cover | 128 of 128 | pass; also M_2 >= .70 |

**P7.** The difference D of the two evaluations of a moment is a conjugation-invariant polynomial of
degree at most four in each of three quaternions. This space has dimension
sum a_i a_j a_k over triangles (i,j,k), a = (5,4,3,2,1), which is 1359. Its reproducing kernel is
k(x,x') = int dr prod_i k4(x_i . r x'_i r^(-1)) with k4 = sum_(n<=4) (n+1) chi_n and k(x,x) <= 55^3.
At 1359 random ancestors the kernel matrix G is nonsingular (smallest Cholesky pivot .2755), so D is
determined by its values there, ||D||^2 = D^T G^(-1) D, and sup |D| <= 55^(3/2) ||D||. The certificate has
margins above 1e-2, so no error of the table that matters to the three signs is compatible with P7.

**P8.** The same three inequalities, with the 2e-14 charge, were covered by the 16 coordinate orthants
of (u,w,z,h) in each of the eight charts and the tensor Bernstein basis of degree eight in six variables. The least
coefficients are .0191 (u), .0865 (ell), .0438 (S), against an a priori rounding bound below 1e-4.
The simplex products of the exact certificate needed 2590 leaves; the orthant boxes need none beyond the roots.

**P4, deviation.** The registration named the pairs of central ancestors without a count. The program took 8 of the 64
ordered pairs, not all of them.

**P9.** The theorem imports its mean floor .56 from N38h (`mean_lo` = .56288, a uniform bound for one
closed corner, with its tail already subtracted). With |M - M_2| <= .000424 from C0r, P9 gives M > .6995 for the connected
corner directly. The import is correct and can be dropped.

## 4. What the theorem does and does not contain

1. **The conclusion is a one-step contraction.** N38k proves K_1 <= v(e)^2 I on centered functions, and then
   uses only K_2 >= 0. The comparison (1+q) K_1 - K_2 <= q I is therefore equivalent in content to
   K_1 <= q/(1+q) I here. No information about the second step enters, and none should be quoted.
2. **The certificate is far from sharp.** At 48 sampled pairs the direct ratio at cap one is at most .0596,
   and the numerical suprema of P2 lie far below the registered bounds.
3. **A tighter allocation is realistic.** Take U = .0575, L_* = .0965, lambda = .16. The finite targets are

       u_K <= .057,   ell_K <= .094,
       S'_K = (1.48625 U0 + .87235 V0 + .0579 V - .93025 Z)/M^2 - 1.48625 <= .084.

   All 128 root boxes pass for each in the double-precision cover (least coefficients .0033, .0030, .0033, rounding bound
   below 1e-4). By C0s with L = .56 they give u < .05745, ell < .09644, S' < .08751 and

       e_join < .08751/(1-.0575)^2 < .0986,   q = .14.

   This is evidence for a prospective exact certificate, not one. It matters for gluing: the one-row
   diameter bound sqrt(e)/(1-e) falls from .572 to .349, while the q = 1/2 comparison
   allows a total row sum sqrt(1/3) = .577. The room left for neighbors rises from .005 to .228.

   **Withdrawn (December 22, later the same day):** the remark that this matters for gluing. YM-GLUE1 shows that a certificate on a graph that fits into a
   torus with a short side of at most five sites cannot imply a volume-uniform gap at this coupling, whatever its constant. The certified version of the
   smaller constant is YM-N41F12.

## 5. Text changes requested

1. State item 1 of section 4 in the theorem note.
2. Replace the imported mean floor by the direct bound, or cite the N38h row and say that it is uniform in the ancestor.
3. "Independently replayed in full by Codex-family readers" can now be followed by this review and its limits:
   the modular acquisitions and the exact simplex cover were not replayed by another model family.

## Reproduction

`cargo build --release --offline --example ym_n41f11x_audit` in `Rust/lattice-gauge`; modes and arguments in the
header of the source. Outputs, the P7 differences and hashes: `ledger/evidence/YM-N41F11x/`. The sealed table is not
redistributed; its digest identifies it.

**Weakest step of this audit.** The hand rederivation of N41 (16) is by one reader, and its direct numerical test
(P4) is at cap one only. A second reader, who had not seen this note, was asked for the same chain
(YM-N41F11y); this verdict was committed first.
