# YM-R211 | Sources for tilted spheres, the parity matching and large Wilson plaquettes

## Result

The cited preprint editions state the sharp one-spin Poincaré bound, the tilted covariance estimate, the sixteen-residue matching and a joint bad-cube estimate. The periodic marginalization, all-eigenvalue comparison and Gaussian observation estimates are separate assertions in the project notes. This is a comparison of statements and selected analytic checks. The Wilson estimates at physical running remain open.

## Labels

**conjectured** for the analytic comparisons here. The statements attributed to individual preprints are reports of what those editions claim. No interval computations were replayed. The primary locators are the versioned identifiers, section, printed page and statement number.

## Evidence

### Identify the edition

Use the printed citation **Deep Bhattacharjee, Ushashi Bhattacharya and James Montgomery Lockwood, *Mass Gap of Four-Dimensional Lattice Yang–Mills Theory for Every Compact Simple Group*, Hexagon preprint 2610.00341v4, October 30, 2026, 70 pages**. All page numbers below are printed pages. The version history dates the v4 deposit to October 30. The landing header displays the latest title, an additional contributor and October 18, the date of the initial deposit. The v4 cover and the history entry resolve the discrepancy. The history lists v7 deposited November 6. Its cover is dated November 4. The document is a preprint.

There is an earlier exact citation for the sphere. Bhattacharjee and Bhattacharya, *Mass Gap of Lattice Yang–Mills Theory up to the Dobrushin Ceiling*, 2610.00341v1, October 18, 2026, §V, Lemmas 4–5, p. 7, Appendix B, pp. 22–23, gives the same Poincaré and moment results. V4 cites the two-author paper as reference [14], p. 69.

### Normalize before comparing

V4 §I, pp. 1–2, uses the coefficient \(N\beta\) of the unnormalized real trace, equivalently \(\beta_W=N^2\beta\) of the normalized trace. For the project’s fundamental \(SU(2)\) density the per-face factor is \(e^{-t(1-\mathrm{ReTr}\,U_p/2)}\). Thus \(t=\beta_W=4\beta\). With unit quaternions, the conditional tilt vector has norm at most \(6t\), by summing the six unit staples. The single-link transport metric is Euclidean chord length on unit \(S^3\). The large-field section uses the matrix distance, with \(d_{\rm HS}^2=2|x-y|^2\). Consequently the bad-plaquette cutoff \(d_{\rm HS}(U_p,I)>\rho\) is exactly \(c_p>\rho^2/4\), where \(c_p=1-\mathrm{ReTr}\,U_p/2\). This conversion follows by expanding the squared matrix norm.

### The one-spin estimate used in R190 and R201

- **R201, lines 5–21, §§1–4.** V4 Appendix I.1, Lemma 122, p. 63, gives exactly the uniform unit-sphere variance coefficient \(1/3\). Appendix J.1–2, p. 66, gives a proof through spherical harmonics and a positive comparison function. An algebra check gives \(3+(4/25)\kappa^2\sin^2\theta\) on the lowest nonradial sector and \(3+(6/25)\kappa^2\sin^2\theta\) on derivatives of nonconstant radial eigenfunctions. Both expressions exceed \(3\) in the interior at nonzero tilt. Integrating the ground-state identity therefore gives strictness for the first positive eigenvalue there. Haar coordinate functions attain the uniform bound at zero tilt. R201 separately compares every ordered eigenvalue with multiplicity to its Haar value by a radial operator factorization. It also gives the growing lower bound \(\max(3,5/4+\sqrt{35}\,\kappa/8)\). Lemma 122 by itself controls only the first positive eigenvalue and supplies no heat-trace or logarithmic Sobolev bound. Present those additional statements with their own derivations and independent review.

- **R190 §3, lines 93–112.** V4 Appendix I.2, Lemma 123(i)–(iii), p. 63, diagonalizes the covariance into the longitudinal variance \(A'\) and three transverse variances \(A/\kappa\), with \(A=I_2(\kappa)/I_1(\kappa)\) and \(A'\le A/\kappa\le1/4\). Part (iv) adds a lower Bessel-ratio bound. Independently, integrating the derivative of \(e^{\kappa u}(1-u^2)^{3/2}\) gives \(\kappa E(1-u^2)=3E u\). Increasing \(\kappa\) reweights \(|u|\) by an increasing likelihood ratio, so \(A/\kappa\) decreases from \(1/4\). Differentiation gives \(A'\le A/\kappa\). This recovers the covariance input for the marginalized curvature. The chordal transport inequality \(W_1(\nu_v,\nu_w)\le |v-w|/4\) is a separate statement in v4 Appendix I, Theorem 125, p. 64, with a harmonic extension and Bessel argument. A covariance bound for linear tests alone does not establish it.

### The same set of links, two different measures

V4 §II, Lemmas 8–9, pp. 6–7, and Appendix A, Table III, p. 58, give the matching used in R190 §3, lines 80–101. String positions from left to right are the successive coordinate labels. Relabel the four axes of R190 from \(1,2,3,4\) to \(0,1,2,3\), then exchange the last two coordinate axes and their direction labels. This takes the eight matched pairs exactly to Table III. For example the direction-0 pairs through 0000 and 0111 stay fixed. Under the swap the R190 direction-2 pair 0010–0110 (direction 1 after relabeling) becomes the Table III direction-1 pair 0001–0101. Each binary square meets exactly one matched edge because the eight matched edges account for 24 incidences and no two share a square. The lift on an even torus consists of closed straight lines.

V4 §III, Lemma 10 and Proposition 11, pp. 7–8, remove links on the segments of a **free box** by gauge transformations. Footnote 10, p. 8, explicitly discusses residual line holonomies on a torus. The conjugacy class of the ordered product around a closed line survives every site gauge transformation. By contrast, the conditional integral of all the selected links in R190 factorizes even on the torus because each plaquette contains just one selected link. It yields a factor \(j(t|w_e|)=2I_1(t|w_e|)/(t|w_e|)\) per link, continuously equal to one at zero argument. Setting all selected links to the identity would yield a different residual density. R207's averaging over the local gauge orbit of noisy spatial observations, §§1–2 and 5, is also a distinct operation. For lattice tree gauge fixing see M. Creutz, Physical Review D 15 (1977), 1128, DOI 10.1103/PhysRevD.15.1128.

### Fixed-coupling comparison

| V4 statement | Quantifier and comparison |
|---|---|
| Theorem 1, p. 2. Proof in §§III–IV, pp. 7–9. | At \(0\le\beta_W<1/3\), exhausting free boxes give a common state on gauge-invariant local observables. Its Lipschitz correlations decay at every rate below \(-\log(3\beta_W)\), and its reconstructed transfer gap obeys that lower bound at positive coupling. The zero-coupling transfer has only its vacuum at nonzero eigenvalue. The count is twelve active partners times \(t/4\). Negative couplings have a restricted statement without the positivity or gap conclusion. |
| Theorem 2, p. 2. Proof in §IV, p. 9. | A ceiling for the specific weighted single-link Dobrushin majorant on plaquette partners outside a forest. Actual coefficients are saturated for the printed line field. The statement allows a different strategy or a block estimate. |
| Theorem 3, p. 2. Proof in §V, pp. 9–11, (2)–(4), Lemmas 12–16 and Proposition 17. | Three active links in each chosen plaquette are updated together. In v4 the positive range extends through \(t=0.345\), with gap at least \(-\tfrac12\log\alpha\). Ten external partners enter the column-sum bound. The rigorous endpoint in the text uses interval estimates. The floating-point search in Remark 18 is outside the theorem. This audit did not replay the certificate. |

These statements concern a free-boundary limiting state and its transfer operator. R190 studies a heat trace of a finite periodic four-slice marginal, with \(0<t<\sqrt{10/107}\). R201 studies a full periodic Poincaré coefficient for \(0<t<\sqrt{24/173}\) plus a finite-strip diagnostic for \(t\le7/20\) under the stated width requirement. The Poincaré estimate of R201 (10) is for the full law of all remaining links, including the integrated spins restored by conditional variance. It holds uniformly after prescribing any residual subset and uses the linear covariance bound. The finite-strip calculation there also invokes R198. The required finite trace in R190 includes multiplicities. Neither a limiting-state gap nor its scalar rate gives that periodic bound by direct substitution. Conversely these auxiliary gradient gaps are different operators from the limiting transfer gap. The three versions’ printed SU(2) plaquette-block endpoints are 0.345 in v4, 0.351 in v6 and 0.348 in v7. Always label a numerical claim by its edition. Each threshold is at fixed bare coupling and stays far below the growing \(t\) of the physical list. See v6 Table II on p. 4 and v7 Theorem 3 on p. 2. For related fixed strong-coupling functional inequalities see Shen, Zhu and Zhu, DOI 10.1007/s00220-022-04609-1.

### Joint large fields and R174/R207

V4 §XII.D, pp. 56–57, concerns the untwisted, **ungauged** periodic law on an isotropic torus of side \(L=2^k\ge4\). Lemma 107 bounds the total action by concavity of the free energy and a product-Haar small-ball bound. For \(t\ge1\), \(0<\rho\le1\), Theorem 108 bounds the probability that every cube in \(A\) has at least one bad plaquette among its 24 square faces by \(q^{|A|}\), with \(q=\min\{1,\exp[6(\log t+C_0)-t\rho^2/16]\}\) and \(C_0=1/2+(2/3)\log(24\pi^3)\). Corollary 109 counts connected sets of cubes with corner adjacency in the sup norm. Corollary 110 localizes the failures of a particular cutoff average at radius \(1/12\). Proposition 111 gives a lower bound on the occurrence of bad plaquettes. V7 retains the corresponding results as Theorem 383, Corollaries 384–385 and Proposition 386.

Three checks clarify the scope.

1. When the bad event is reflected into every cube, each plaquette can witness at most four cubes. Consequently \(S\ge L^4\rho^2/16\). The graph of unit cubes has 80 neighbors, so a depth-first walk on a spanning tree gives at most \(80^{2(r-1)}\) choices per root for a connected set of size \(r\). These elementary factors reproduce the denominator 16 and the animal bound \(L^4(6400q)^r\). The underpinning is reflection positivity and chessboard replication, a classical method. See Fröhlich, Israel, Lieb and Simon, *Phase transitions and reflection positivity. I. General theory and long range lattice models*, Section 4, Theorem 4.1, and Osterwalder and Seiler on lattice gauge reflection positivity, DOI 10.1016/0003-4916(78)90039-8.

2. If \(t=(B+o(1))\log L\) with fixed \(B>0\) and fixed \(\rho\), the printed animal bound already tends to zero for every fixed integer \(r>64/(B\rho^2)\). Indeed its logarithm is at most \([4-rB\rho^2/16+o(1)]\log L\). Thus bounded cluster size **in lattice units**, with high probability on this sequence, is already a consequence of their estimate. At fixed physical side \(L a\), Corollary 109 asserts vanishing physical diameters in probability for fixed \(\rho\), dyadic \(L\to\infty\), \(a\to0\) and \(t=t(L)\to\infty\) at arbitrary speed. This last limit allows growing lattice diameters. These are asymptotic statements. The one-loop illustration in Proposition 111 reports vanishing probability that the entire lattice is good at \(B=11/(3\pi^2)<4/3\). That conclusion uses its separate lower bound and was not independently derived in this check. Bounded clusters can coexist with many defects. The example following the proposition forces one of six staples opposite the other five, making the selected plaquette bad with conditional probability tending to one. Unconditional dilution supplies neither worst-exterior mixing nor relaxation of the full field. [V4 §XII.D, pp. 56–57](https://hexagonmath.org/pdf/2610.00341v4#page=57)

3. R174 §1, (1)–(4), softens a chosen collection of plaquette prices and compares partition functions at two positive couplings. It uses four applications of a positive-slab trace inequality. The note allows unequal periodic sides of length at least three and separately describes an unnormalized, signed seam comparison with untwisted denominator. Under its bound on \((\log t)/m\), the resulting exponential moment is at most \(\exp(C|A|)\) at tilt \(\gamma t\) for any fixed \(0<\gamma<1\). A single-face moment immediately gives \(E c_p^2=O(t^{-2})\), as used in R207 §3, (5), lines 81–100. In contrast, direct integration of the printed v4 Theorem 108 tail at one face has crossover \(u\) of order \((\log t)/t\) for \(c_p>u\), because \(\rho^2=4u\) and the prefactor is of order \(t^6\). Up to the range \(u\le1/4\), this integration gives \(O((\log t)^2/t^2)\) for the second moment. The rest costs exponentially little by the tail at \(u=1/4\) and \(c_p\le2\). Theorem 108 alone therefore does not supply the log-free calculation from the printed single-parameter tail bound, even on its dyadic geometry. R207 uses the log-free scale to reach \(U=o(\sqrt t\,m^{-3/4})\). Its intermediate-precision estimate still needs an argument for gauge-invariant spectral weight.

### Attribution for a future manuscript

Credit the two-author v1, Lemmas 4–5, and the three-author v4, Lemmas 122–123, for the uniform tilted-sphere gap and covariance. Credit v4, Lemmas 8–10 and Table III, for the matching and its free-box gauge interpretation. Credit v4, Theorem 108 and Corollary 109, for joint fixed-threshold bad cubes and their cluster consequence. Cite the project’s separate derivations for its periodic measures, transformed operators and requisite multiplicity or observation bounds. An external proof of those latter statements or a proof of physical mixing has not been identified by this bounded comparison. No conclusion about priority follows.

The compared project files are under `docs/plans/yang-mills-mass-gap/notes/`.

- `YM-R174-erasing-regions.md`, §1, equations (1)–(4).
- `YM-R190-heat-calibration.md`, §§3–6.
- `YM-R198-derivative-free.md`, equation (6), as an input for the width test of R201.
- `YM-R201-tilt-gap.md`, §§1–7, especially equations (1), (3), (5)–(7), (10) and (11).
- `YM-R207-gauge-window.md`, §§1–3, 5 and 7, equations (1), (5) and (15).

## Not done / not checked

GAP: independent verification of the external interval computations and the later multiscale analysis falls outside the scope of this source check. No bound on the physical relaxation rate follows here.

## Resume here

Retain edition numbers and distinguish the free box state, the finite periodic measure, the type of generator and the observable class when citing these claims.
