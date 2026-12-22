# YM-NA2. Sign of the first non-abelian correction to the block gates and to the split angle

> **Review notice, December 22, 2026.** Independent review YM-NA2r (`a70a0b597`): accepted with corrections. Two statements below are **rejected** and must not be used:
> (1) the values +.0189, +.0238, +.0259 are averages over the three spatial levels and colors, not first-order slopes of the maximal correlation; for the split [2,1,1,1], (2,1) the top
> level is simple and its first-order slope is zero. (2) The inference that criterion BI fails, and that no expansion exists, does not follow; the review gives a counterexample. The averaged
> cancellation (Proposition 2) and the computed numbers stand with that reading. YM-R552star has since been reviewed (`f8f0b0fb4`, `1635ac0b3`).

Claude Opus 5.5 (`claude-opus55-na2`), December 21, 2026. Base: master 087cfdb1a. Weak-coupling calculation with exact small models as tests. No measurement, no GPU.

SU(2) with beta = 4/g^2. "Deviation" is the maximal correlation delta (pair) or rho (split); "gate" is g = 1 - delta or the smallest eigenvalue for a cube. **A positive shift of rho or delta, or a negative shift of a gate, is unfavorable.**

## Result

1. **Order.** The correction depends on the pins.
   - *Flat pins:* it is of order 1/beta, that is g^2, and not g^4.
   - *Pins from the law's own exterior ("typical pins"):* for a given pin field, a degenerate level splits at order g, with zero average over color and level. The average over the level shifts at order g^2. The coefficients below are this average, taken over the pins as well.
2. **An exact control (Proposition 2).** For typical pins the U(1) Wilson coefficient is **exactly zero**, and the SU(2) coefficient is the same for every single-plaquette action. So the typical-pin coefficient is purely non-abelian. For flat pins neither statement holds.
3. **Split angle, the present target.** Boxes cut in the middle, average over the lowest triplet:

   | box | n, h | rho for the free field | flat pins | typical pins | first-order term, typical pins |
   |---|---|---|---|---|---|
   | [2,1,1,1] | 2, 1 | 0.1720 | -0.0521/beta | **+0.0189/beta** | +0.035/beta^(1/2) |
   | [2,1,1,1] | 3, 1 | 0.2281 | -0.0580/beta | **+0.0238/beta** | +0.044/beta^(1/2) |
   | [2,2,2,2] | 2, 1 | 0.2683 | -0.0633/beta | **+0.0259/beta** | +0.042/beta^(1/2) |

   **For typical pins the first non-abelian correction raises rho, away from passing,** in all three splits. Relative to rho it is +0.110, +0.105 and +0.096 over beta. Flat pins give the opposite sign.
4. **Cube gate g_4: no sign.**
   - *Flat pins:* the gate improves in every cube and star computed. For the r = 4 cube at n = h = 1, g = 0.8377 + 0.157/beta.
   - *Typical pins, full cubes:* +0.0087, +0.0209, +0.0212 (over beta) for r = 2, 3, 4 at n = h = 1, but -0.0153 for r = 2 at (n, h) = (2, 1), the overlap ratio of the program. The sign depends on the mesh and overlap. The r = 4 cube at (2, 1) was not computed.
   - YM-R552star (unreviewed) finds that no value of g_4 certifies anything, so this question is closed here.
5. **Corner pairs.** Flat pins lower the deviation, typical pins raise it (+0.030 and +0.037 over beta at (2,1), plus a positive term of order beta^(-1/2)). Perturbation theory does not change the ultraviolet limit 1/2 of YM-CROSS; it changes the approach to it.
6. **Meaning.**
   - In the quantities where a sign is obtained, weak coupling moves typical pins **away** from the patch criterion. A continuation from weak coupling toward it has no support here.
   - A sign at order 1/beta says nothing by itself about the physical scale, where g^2 is of order one.
   - Tests that replace the actual collar law by flat pins, as test NA2 of the mechanism survey proposed, can give the wrong sign.

No mass-gap claim is made. Nothing is proved about the Wilson, induced or native law at finite coupling.

## Labels

- 1, 2: **conjectured** (paper proofs in Sections 1 and 2, no second reader). The cancellation in 2 is **reproduced** numerically to 4e-14.
- 3, 4, 5, numbers: **computed**, one author. The flat-pin formula and the pin formula for a nondegenerate level are **reproduced** on exactly solvable models (T1 to T3). The degenerate case and the cluster engine are checked by gauge invariance and by agreement of two programs, not by an exact model.
- 5, statement on the limit 1/2: **conjectured**. It uses YM-CROSS, which is unreviewed, and asymptotic freedom.
- 6: assessment.

## Evidence

### 1. Definitions and order

**Reduction.** For two overlapping boxes with exclusive parts X, Y and fixed pins, the gate is 1 - rho, with rho the maximal correlation of functions of X and of Y that are invariant under gauges trivial at pinned vertices. No vertex is touched by links of both parts. So one spanning forest makes the invariant functions of X all functions of its remaining links, and the same for Y.

**Expansion.** Put U = exp(x/beta^(1/2)) with x a pure quaternion. The action is (1/2) x^T Q x plus a cubic term of relative order beta^(-1/2) and a quartic term of order 1/beta, to which the Haar measure adds (1/3)|x|^2 per link. With canonical variates (u, v) of correlation rho_0, a tilde for multiplication by D = Q^{-1}, and the remaining canonical system rho_i, u_i, v_i:

    c = (1/2) { 2 C(u,v) - rho_0 [C(u,u) + C(v,v)] + sum_ij [rho_0 (a_ij^2 + b_ij^2) + 2 rho_i rho_j a_ij b_ij] / (rho_0^2 - rho_i^2 rho_j^2) }.

C is the one-loop coefficient of the covariance. a_ij and b_ij are the cubic vertex between v - rho_0 u, respectively u - rho_0 v, and quadratic functions. The last sum raises rho.

**Proposition 1 (order).** At a fixed finite patch:
- (a) Flat pins: the expansion on the branch that starts at (u, v) has only integer powers of 1/beta. This follows from the symmetry x -> -x, beta^(1/2) -> -beta^(1/2). The first coefficient is not zero (Section 4).
- (b) Pins y = b/beta^(1/2): the term of order beta^(-1/2) is eps^{abc} tau^a_{ij}(b), with tau antisymmetric in the level indices i, j. It vanishes if the level is simple, and always has zero trace.
- (c) For flat pins the maximal correlation satisfies liminf beta (rho(beta) - rho_0) >= c, since c is attained by explicit test functions. **There is no upper bound**: other regions of configuration space could carry a larger correlation at large beta, and this is not excluded. So a positive c is a statement about the operator norm, a negative c only about this branch.
- (d) On second-order functions of the Gaussian law, P tensor P <= (P tensor 1 + 1 tensor P)/2, so no higher chaos lies below the linear gate at beta = infinity.

**Proposition 3 (no uniform constant over pins).** The second-order shift is c_flat + Lambda(b) with Lambda a quadratic form in the pin field. For the smallest splits the average of Lambda is positive (+0.071 and +0.082 for [2,1,1,1] at (2,1) and (3,1)). So there are pin fields b with Lambda(b) > 0, and Lambda(tb) = t^2 Lambda(b) is unbounded. For every K there is therefore an event of pins, of probability bounded below as beta grows, on which the shift exceeds K/beta. The input of YM-R552bi (2) needs one angle for all pins up to a defect of vanishing mean. At fixed physical cell size the probability of such pins does not vanish, so the angle required there is an essential supremum over pins, and **it has no expansion in g^2.** The coefficients of this note describe typical pins only.

### 2. The exact cancellation

**Proposition 2.** Let the pins be drawn from the infinite-volume law itself. Then the term -|s_p|^4/24 of the action, with s_p the linear plaquette field, does not contribute to c for any gate or split, in U(1) or SU(2).

*Proof.* In the tadpole of a conditional variance, the background from outside the block and the fluctuation inside add up to the covariance of the full lattice law. So every plaquette enters with the same variance <s_p^2> = 1/2 per color, and by color symmetry the contracted term is a constant times sum_p s_p^2. The quadratic form is rescaled by a constant, and gates and correlations do not depend on its scale. The term has no part of order beta^(-1/2), so it mixes nothing. For U(1) it is the only term. QED

- For flat pins the plaquette variance is smaller near the pins, and the U(1) coefficient is not zero: -0.0059 for the split at (2,1). It is a lattice effect of the Wilson action. For SU(2) the same term gives 5/3 of the U(1) value, and "Manton" below is the action without it.
- The remaining SU(2) terms are the commutator terms and the Haar measure.

### 3. Tests

| Test | Content | Outcome |
|---|---|---|
| T1 | Five-link SU(2) model with cubic, quartic, Haar and mixing terms; exact law by Bessel functions, Richardson extrapolation | -0.27216553 and -0.17305698, all printed digits agree |
| T2 | The same with U(1) | -0.01171775, all digits; first version uninformative (0 = 0), replaced |
| T3 | SU(2) model with non-flat pins, three-dimensional quadrature | three shifted levels agree to six decimals, after a correction |
| T5 | Two different forests | flat: below 1e-10; triplet averages of all three splits, typical pins: below 2e-11 |
| T6 | Pure-gauge pins give no second-order change | below 1e-8 of the parts |
| C1 | Pair through the cluster engine (random forests for every block) | flat: 8 digits; typical pins: 8 digits after averaging over the level |
| C4 | Proposition 2 | below 4e-14 |

**Errors found by these tests**, all before the results that use them (addenda 1, 3, 6):
- a missing term for the antisymmetric combination inside the lowest level (T3);
- missing nonlinear gauge transport of the trial functions (C1);
- a missing norm term of degenerate perturbation theory for typical pins (C1);
- a wrong gauge for the exterior in the lean engine.

One wrong inference was posted on the tracker and withdrawn: that the typical-pin sign depends on the action. Proposition 2 excludes it.

### 4. Splits and pairs

**Splits.** The three lowest cross-section modes form a triplet in the continuum and split slightly on these lattices. Single-level coefficients then contain large canceling terms: at (3,1) they are +18.07, +18.07 and -36.07, and their average is +0.0238. Only the average is meaningful.

| box, cut in the middle | n, h | rho free | flat, Wilson | flat, Manton | flat, U(1) | typical pins, SU(2) | first order, times beta^(1/2) |
|---|---|---|---|---|---|---|---|
| [2,1,1,1] | 2,1 | 0.17202 | -0.0521 | -0.0423 | -0.0059 | +0.0189 | +0.035 |
| [2,1,1,1] | 3,1 | 0.22810 | -0.0580 | -0.0484 | -0.0058 | +0.0238 | +0.044 |
| [2,2,2,2] | 2,1 | 0.26833 | -0.0633 | -0.0536 | -0.0058 | +0.0259 | +0.042 |

The first-order column is the mean over pins of the largest eigenvalue of the first-order matrix on the triplet. It is positive by construction, because the matrix has zero trace. The top level at (2,1) was computed by two programs, 0.18090193 in both.

**Corner pairs** (deviation, coefficient of 1/beta):

| offset | n, h | delta free | flat pins | U(1), flat | typical pins | first order, times beta^(1/2) |
|---|---|---|---|---|---|---|
| (1,1,1,1) | 2,1 | 0.18298 | -0.0320 | -0.0086 | +0.0300 | +0.057 |
| | 3,1 | 0.18347 | -0.0316 | -0.0085 | +0.0301 | +0.057 |
| | 4,1 | 0.18353 | -0.0316 | -0.0085 | | |
| | 3,2 | 0.22906 | -0.0469 | -0.0088 | | |
| | 4,2 | 0.22961 | -0.0468 | -0.0087 | | |
| (1,1,1,0) | 2,1 | 0.23861 | -0.0439 | -0.0083 | +0.0369 | +0.042 |
| | 3,1 | 0.26138 | -0.0441 | -0.0080 | +0.0405 | +0.044 |
| | 4,1 | 0.27520 | -0.0445 | -0.0078 | | |
| | 3,2 | 0.27569 | -0.0603 | -0.0082 | | |
| | 4,2 | 0.29232 | -0.0601 | -0.0080 | | |

*The ultraviolet claim of YM-CROSS.* At fixed mesh and bare coupling the correction changes the finite-n value by the amounts above. In the continuum limit at fixed physical size the bare coupling tends to zero. A mode concentrated at distance r from the crossing sees g^2(r), which also tends to zero, so the lower bound 1/2 stands and only the approach changes. *Heuristic:* for typical pins the correction is positive and decays with scale like g(r) or g^2(r), that is like (ln 1/r)^(-1/2) or (ln 1/r)^(-1). The free field approaches 1/2 from below faster, like (ln n)^(-2). The non-abelian term could then push the limit above 1/2, but not below.

### 5. Cubes and stars

Gate, coefficient of 1/beta. The typical-pin column is an average over the lowest level.

| cluster | n, h | g free | flat, Wilson | flat, Manton | flat, U(1) | typical pins |
|---|---|---|---|---|---|---|
| [2]^4 | 1,1 | 0.78271 | +0.0976 | +0.0807 | +0.0101 | +0.0087 |
| [3]^4 | 1,1 | 0.82463 | +0.1361 | +0.1142 | +0.0132 | +0.0209 |
| [4]^4 | 1,1 | 0.83769 | +0.1571 | +0.1319 | +0.0151 | +0.0212 |
| [2]^4 | 2,1 | 0.61715 | +0.1102 | +0.0947 | +0.0092 | -0.0153 |
| [2,2,1,1], covered star | 2,1 | 0.70781 | +0.0797 | +0.0657 | +0.0084 | (-0.1015) |
| [2,2,1,1] | 3,1 | 0.62219 | +0.0776 | +0.0662 | +0.0068 | |
| [2,2,2,1] | 2,1 | 0.58585 | +0.1001 | +0.0856 | +0.0087 | (-0.0164) |
| [3,2,2,1] | 2,1 | 0.52670 | +0.1007 | +0.0866 | +0.0085 | (-0.0170) |
| [3,3,1,1] | 2,1 | 0.60034 | +0.0928 | +0.0775 | +0.0092 | (-0.0708) |
| [4,4,1,1] | 2,1 | 0.54395 | +0.0968 | +0.0814 | +0.0092 | |

- **Values in parentheses are not reliable as signs.** These clusters have a simple lowest level with a near neighbor, and the small denominator enlarges the coefficient. The box [2,1,1,1] shows the size of the effect: -0.181 for the single level, -0.019 for the average over the triplet. For full cubes the lowest level is an exact triplet, and the problem does not arise.
- The lean engine gave -0.027 for [3,2,2,2] and -0.061 for [3,3,2,2] at (2,1), with the same reservation. Its registered acceptance test on [2]^4 at (2,1) is incomplete: one vector of the triplet gives -0.0160 against the average -0.0153, and the other two were canceled. On [2,2,1,1] and on [2]^4 at (1,1) it agrees to 1e-5. The run [4,2,2,2] was canceled.
- Typical pins also give a first-order term on the cubes, about -0.026/beta^(1/2) at (2,1) and -0.009/beta^(1/2) for [4]^4 at (1,1) (from the first-order weight, by scaling with the pair).
- At (1,2), [2]^4 gives +0.0282 (flat) and +0.0001 (typical pins). The iteration stopped at its rounding floor there, residual 3e-5.
- **Maxwell gate of full cubes at the overlap of the program** (new, matrix-free): 0.61715, 0.46083, 0.35702, 0.28153 for r = 2 to 5 at (2,1), and 0.49739, 0.33271, 0.23487 for r = 2 to 4 at (3,1). The value 0.357 is below the threshold 7/16 that Theorem B of YM-R552opt needs even for ideal corner pairs.

### 6. Reading for Q_B, the split condition and (N)

- **Split condition (YM-R552star 7.1).** It needs angles near 0.04. The free values here are 0.17 to 0.27, and the leading correction for typical pins is positive. So the angle must fall by an order-one factor that leading-order weak coupling does not supply and whose sign it does not indicate.
- **(N)** of YM-CMV7root concerns balanced tests on growing windows. For a field smeared over R much larger than the cell, the ratio of block energy to variance compares the coupling at the cell with the coupling at R. The leading logarithm of asymptotic freedom lowers that ratio, that is, toward slower tests. This is an expectation (from memory, unverified), not computed here, and it fails once g^2 ln(R/ell) is of order one. The argument of this note does not extend to (N).
- **U(1).** For typical pins the leading correction vanishes, so at this order U(1) stays at the free value. The non-abelian theory leaves it, in the unfavorable direction for splits and pairs. A mechanism that helps must act beyond this order.

### 7. Programs, registration, outcomes

Registration `ledger/evidence/YM-NA2/registration.md` (17b1aa5a9) and addenda 1 to 7 in the same directory, each committed before the runs it covers. Programs, standard library only: `Rust/exact-transfer/examples/ym_na2_correction_sign.rs` with `ym_na2/cluster.rs` and `ym_na2/lean.rs`. From the repository root:

```sh
rustc -O --edition 2021 -C codegen-units=1 -C target-cpu=native \
  Rust/exact-transfer/examples/ym_na2_correction_sign.rs -o na2
nice -n 19 ./na2 tests                      # T1 to T4, 25 s
nice -n 19 ./na2 split 2 1 2 1 1 1 1 1 1    # smallest split, 15 s
nice -n 19 ./na2 split 3 1 2 1 1 1 1 1 1    # n = 3, 4 min
nice -n 19 ./na2 split 2 1 2 2 2 2 1 1 1    # box [2,2,2,2], 11 min
nice -n 19 ./na2 geometry 2 1 4 1 1         # corner pair (1,1,1,1)
nice -n 19 ./na2 cpair 2 1 4 1 1 0          # the pair through the cluster engine
nice -n 19 ./na2 cluster 1 1 4 4 4 4 1 1 0  # r = 4 cube at n = h = 1, 3 min
nice -n 19 ./na2 gauss 2 1 4 4 4 4          # Maxwell gate
```

Outputs are in `ledger/evidence/YM-NA2/`, subdirectories `pair`, `cluster` and `split`. They come from several builds of the same formulas. Later builds reproduce the printed digits of earlier ones on [2,2,1,1], the pairs and [2]^4 at (1,1). A complete rerun with the last build was canceled when the target changed. Outputs before addendum 6 print a value "Manton-flat plus pins", which is meaningless. `pair/pins-*` come from the build after addendum 3. All production runs: one core, nice 19, address space at most 500000 KiB. One set of regression checks (12 s) ran without nice, and a few short checks and compilations overlapped a running batch. Runs that exceeded the cap were stopped and are listed in the addenda.

**Scorecard.**

| Prediction | Outcome |
|---|---|
| P1, P7: all tests pass | **failed at first run** (T3, C1), hold after the corrections above |
| P2: flat pins raise the pair deviation | **failed** |
| P3: typical pins give a larger value than flat pins | held |
| P4: U(1) at most 0.1 of SU(2) at (4,2), decreasing with n | **failed** (0.19 and 0.13; no clear decrease) |
| P5: triple degeneracy for (1,1,1,1) | held |
| P6: free deviations in [0.03, 0.25], increasing | increase held, range **failed** (0.292) |
| P8, P12: flat coefficient relative to g falls with r | **failed**, it rises up to r = 4 |
| P9: typical pins worsen every cluster | **failed** (cubes at (1,1)) |
| P10: flat pins improve the star | held |
| P11: r = 3 above r = 2 for typical pins at (1,1) | held |
| X1: [3,2,2,1] above -0.0164 | **failed** (-0.0170) |
| X2: Maxwell g_4 in [0.30, 0.55] | held (0.357) |
| X3: negative, below 0.08 relative | sign held, size **failed** for [3,3,2,2] (0.118) |
| Splits: flat negative, typical positive | held |

The registered decision rule for the pair gives "undecided or dependent", since flat and typical pins have opposite signs.

## Not done / not checked

- **No continuum value.** Splits are at n <= 3 with h = 1. The registered flat-pin run at (4,2) was canceled for time; it could not change the decision. Whether the coefficients converge as n grows with h/n fixed is open.
- Larger splits of YM-R552star (7.1), up to side 8, were not computed. Only the listed boxes were.
- Propositions 1 to 3 have no second reader. Proposition 1 (c) assumes that Laplace asymptotics may be applied to the test functions at a fixed lattice, which is standard since flat pins have a unique minimum in a tree gauge.
- The degenerate and nearly degenerate pin formulas have no exact-model test.
- Pins are those of the Wilson law at leading order, not of the native output law.
- The gauge-fixed expansion assumes that rare regions do not matter. For typical pins this is an assumption for almost every b, not proved.
- YM-CROSS and YM-R552star are used as they stand on their branches (a50c6558a and 69b22ff65, sibling lines not on master), unreviewed.
- No nonperturbative statement. The size of the correction at beta near 2.3 is not claimed.

## Questions for the strategist

1. Proposition 3 says that the angle in YM-R552bi (2), and the gates of (Q), are essential suprema over pins at fixed physical cell size. Does the program intend this, or should the input be restated with pins of small but fixed probability charged differently?
2. Codex review, in this order: Proposition 2; the second-order formula for typical pins with a degenerate level (norm term, triplet average); the transport terms of the cluster engine (needed only for cubes).

## Resume here

Done: definitions, order, exact cancellation, tests, pairs, cubes, the smallest splits. Next: the same split at (4,2) with typical pins, which needs a faster pin average (the lattice-propagator form of `lean.rs` carries over), then an exact-model test with a degenerate level. The cube-gate branch of this packet is closed unless YM-R552star is overturned.
