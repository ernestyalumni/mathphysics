# YM-R552scan/scana — Independent Codex paper audit

## Verdict

**REVIEW accept**, for the fixed-regulator ordinary pinned Wilson operator reductions at R552scan `6cfa339d8` and R552scana `2246a7116`. This is a separate same-model-family session. No numerical run or independent-model-family certification was performed.

The proposed directed enclosures imply a weak physical-block gate if the certified sweep norm and mean pin defect have the stated bounds. No such bound for a returned native patch is established in these notes. The conditional-law transfer and the separate persistence premise are detailed below.

## 1. Projection algebra and actual Wilson law

1. R552scan (1) follows directly from the vector identity. With \(e_i=f_{i-1}-f_i\), orthogonality gives \(D=\sum_i\|e_i\|^2\). Also
   \[
   D+\|f-Sf\|^2=2\operatorname{Re}\sum_i\langle (1-P_i)f,e_i\rangle
   \le 2\sqrt{D}\left(\sum_i\|(1-P_i)f\|^2\right)^{1/2}.
   \]
   Dividing if \(D>0\) yields the stated coefficient four. The case \(D=0\) follows by positivity. The same proof applies to repeated projections at the cost of counting every occurrence. For a single full sweep the energy is the required unnormalized sum with each physical block counted once.

2. Every actual conditional projection is self-adjoint and fixes constants. For the centered function, a norm bound \(q\) gives \(g=(1-q^2)/4\). The side-16 threshold in R552star `69b22ff65`, Theorem 4.1, is \(434927078912/2043524571361<2129/10000\). At \(q=77/200\) the coefficient is \(34071/160000>2129/10000\). This comparison uses that particular coefficient criterion, including its dependencies. On a bad pin, the centered sweep is merely a contraction. For a bounded real test of oscillation one, its variance is at most \(1/4\), so a bad-pin probability tending to zero suffices. A fixed positive probability with no variance control does not yield a zero weak defect.

3. The unitary multiplication by the square root of the **actual** pinned density gives precisely the unit fiber vector \(v_B=e^{V_B/2}/\sqrt{Z_B}\). The complement factor cancels before forming this vector. In the overlapping sweep path, each link's final update determines its endpoint coordinate and each earlier occurrence introduces one integrated Haar variable. Their total count is \(\sum_j|B_j|-m\). The square-root ratios telescope to the true geometric-mean path in (5). Positive continuous fixed-mesh conditional densities on a compact domain give a continuous positive Hilbert–Schmidt endpoint kernel. Reversing observable order gives the adjoint and leaves singular values unchanged.

4. The exact common vector \(\sqrt{\rho}\) is fixed by every conjugated projection. Norm preservation in a product of orthogonal projections forces every constituent to fix the input. With coverage, fixedness means independence of each coordinate in a covered block, up to sets null for the positive Haar-equivalent law. Coordinate Haar integrations therefore give a constant function in the original Hilbert space. The exact singular value one is simple and the second singular value gives the centered norm. This is on the full function space, so it also gives the upper bound required on the admissible invariant subspace.

## 2. Haar cells, polynomial fibers and finite rank

1. For R552scan (7)–(10), one plaquette's trace changes by at most the sum of its four chord changes. The local potential charge is \(4\beta d_B\eta\), and normalization doubles it to \(8\beta d_B\eta\). For the two positive unit fiber vectors, the operator distance of their rank-one projections is \(\sqrt{1-\langle v,\tilde v\rangle^2}\le\|v-\tilde v\|\). The log ratio enclosure gives the claimed uniform charge. In a color of disjoint blocks with no plaquette touching two blocks, the conditional law factors, and the squared affinities multiply. The square-root sum of squared individual charges and the stated color telescope follow. The argument uses the actual plaquette incidence graph.

2. Each Haar-cell rounded projection commutes with the cell averaging of every exterior link and absorbs the cell averaging of each updated link. Because all links are updated, the rounded sweep absorbs the full tensor averaging on both sides. Its rank is bounded by \(K^m\), even for overlaps. The block tables arise from a **single** discretized Wilson law with weights \(w_Ie^{V(r(I))}\). The simple singular value one is therefore exact. The trace subtraction of one is justified for this finite table. A general finite certificate whenever the true norm is strictly below the target requires an adjustable split of the norm margin between the table bound and the cell error. The particular \(3/8+1/100\) sufficient test is not a necessary division.

3. For R552scana (1), the positive Taylor product loses at most \(d_B 2^{-(D_B+1)}\) in relative mass by the Poisson upper-tail estimate and the product inequality. Repeated link occurrences are charged by their full multiplicity. Exterior normalization is a separate problem. The cube extension employs the *linear* quaternion adjoint, keeping analyticity in complex scalar coordinates. The matrix norm of a real quaternion equals its Euclidean norm. Perturbing one coordinate by \(h\) gives plaquette half-trace change at most \(4h(9/4)^3<48h\). Thus the choice of \(h\) in (3) gives a normalizer in the open right half-plane and a single-coordinate reciprocal square-root bound. No joint polyellipse is needed.

4. For (4)–(5), single-coordinate Chebyshev truncation has real sup norm at most \(2L+1\), and its tail is at most \(2M\rho^{-L-1}/(1-\rho^{-1})\). The telescope on the real cube gives the factor \((2L+1)^{s-1}\). The elementary maximum of \(\log(2v)-av/(2s)\) is \(\log(4s/a)-1\), so the stated degree is sufficient. The same separate analyticity bounds justify the DFT aliases in Section 5: telescope the one-dimensional alias errors with the other coordinate integrations or averages of norm at most one, and charge all retained coefficients in the real sup norm. Use a real even coefficient polynomial in the implementation.

5. The Newton step in (7) is necessary to maintain the stated contraction argument. From \((1-\tau)^2\le v_0/v\le 1+\tau\), one obtains \(|A-1|\le4\tau\le1/4\), and
   \[
   \|w\|^2=1-(A-1)^2(4-A)/4
   \in[1-13\tau^2,1].
   \]
   The normalized direction has pointwise ratio in \([1-3\tau,1+4\tau]\). The norm defect in each color is at most \(13\sum_B\tau_B^2\) and the normalized direction error at most \(4\sqrt{\sum_B\tau_B^2}\). Since disjoint noncoplaquette fibers and their normalization polynomials factor in that color, the color telescoping is justified. All factors are contractions. The common tolerance choice in (8) proves its stated error.

6. After the last update of a link, the polynomial dependence on that coordinate is reset to degree at most \(j_{B,e}\). Every subsequent exterior block multiplies by at most two factors of its polynomial vector, adding at most \(2j_{B,e}\) to the degree. Integration over other coordinates preserves degree. Thus \(J_e=2\sum_Bj_{B,e}\) bounds the output degree. Reversing the product proves the same for its adjoint, and the tensor polynomial space contains both ranges. Its local dimension is \(\sum_{n=0}^J(n+1)^2\), the total Peter–Weyl dimension through twice-spin \(J\). Compact perturbation inequalities apply. Unlike the rounded Haar table, the Newton factors need not fix an exact common normalized vector, so the correct trace subtraction is only \((1-\Delta)^{2r}\).

## 3. Independent elementary overlap and normalization control

As a paper control, take three independent Haar variables with the overlapping blocks \(\{1,2\}\) and \(\{2,3\}\). Both updates fully integrate their indicated coordinates. Their product is the rank-one full expectation. There are four draws, of which three give final coordinates and the first draw of coordinate two is integrated out. This tests the path count and the two-sided finite rank with an overwritten coordinate.

Replace each exact constant fiber vector by a constant of norm \(b\in(0,1)\), as allowed for a positive contractive approximation to its projection. Their product is \(b^4\) times the exact rank-one expectation. Its trace power is \(b^{8r}\). Subtracting one gives a strictly negative supposed upper bound on a nonnegative second singular-value power. The correct subtraction with the operator loss \(1-b^4\) instead gives zero exactly. This shows the normalization warning has content even for two overlapping updates.

Neither construction yields a dimension-independent cost. At fixed positive physical mass the Gaussian fine-site obstruction in R552scan Section 5 also checks: its centered linear slow mode has energy quotient \(\lambda_1(H)/(8+(ma)^2)=O(a^2)\). Repeating only finitely many fine-site sweeps still leaves norm tending to one by the projection bound with repeated occurrences. Bounded clipping approximates that test in the fixed-mesh Gaussian \(L^2\) space. Genuine physical block conditional integrations are a necessary distinction in applying this criterion.

## 4. What would suffice for an actual native gate

The local Wilson conditional in R552scan and the pinned comparison law in R552ir `69b22ff65`, Section 1.1 and (1.1), are different objects. R552az `0bac04101`, (1)–(4), proposes a positive finite-range reference \(\gamma\propto\exp(\Phi-B)\) for the actual ordinary native output \(\nu\), with
\[
 D(\nu\Vert\gamma)\le 2M_{\rm sites} b_k,\qquad b_k=o(a_k^j)\quad(j>0).
\]
Accept this bound, its producer assumptions and interaction range as hypotheses here. There is a useful direct conditional-law comparison on **finite windows**, in addition to the conditional mutual information in R552az.

Pack \(n_{\rm patch}\) disjoint fitting windows \(W_i\) in the returned torus. Each contains a full fixed physical index patch interior \(V_i\) including all its overlapping blocks, and its collar \(C_i\) wide enough for the range of \(\gamma\). Choose the packing with \(n_{\rm patch}\ge M_{\rm sites}/(2w)^4\) for a window side \(w\) in sites. Put \(U\) equal to the complement of *all* the patch interiors. Conditional on \(U\), the finite-range specification of \(\gamma\) factorizes over the \(V_i\), with factors \(\gamma_i(V_i|C_i)\). The entropy chain rule and decomposition into total correlation plus marginal relative entropies yield
\[
 \sum_i {\mathbb E}_{\nu}D(\nu(V_i|U)\Vert\gamma_i(V_i|C_i))
 \le D(\nu\Vert\gamma).
\]
Now choose pin variables \(y_i\) containing \(C_i\) and lying inside \(W_i\setminus V_i\). These variables belong to \(U\). Convexity of relative entropy in its first argument gives the same inequality with \(\nu(V_i|U)\) replaced by \(\nu(V_i|y_i)\). By translation averaging of identical windows and reference terms, or by the averaged version over the packing, Pinsker followed by Jensen gives
\[
 {\mathbb E}_{y}{\rm TV}\bigl(\nu(V|y),\gamma(V|C)\bigr)
 \le \sqrt{(2w)^4 b_k}.
\]
This quantity vanishes faster than each mesh power when \(w=e^{O(\log(1/a_k))}\), under the proposed entropy and range hypotheses. Windows, patch size and pin geometry must fit in the prescribed return order. In particular, the derivation does not bound the sum of conditional errors where every patch is conditioned on the full torus exterior of that one patch. In the entropy sum, \(U\) excludes all the interiors. The difference is important: for fair bits conditioned on even parity, the KL to the independent law is \(\log 2\), but each singleton's KL conditional on all the other bits is \(\log 2\). A strictly positive perturbation of that parity law has the same obstruction.

For two probability laws \(p_y,q_y\) on the same free patch, let \(d_y={\rm TV}(p_y,q_y)\) with the supremum-event convention. Let a bounded real function \(f\) have oscillation \(L\). Both variance and the energy for any block \(B\) are infima of squared prediction losses,
\[
 \operatorname{Var}_p f=\inf_c {\mathbb E}_p(f-c)^2,\qquad
 E_{B,p}(f)=\inf_{h\,\text{outside }B}{\mathbb E}_p(f-h)^2.
\]
Every predictor can be clipped to the range of \(f\), so each loss is in \([0,L^2]\). Both infima are therefore \(L^2\)-Lipschitz in TV, uniformly over the bounded tests. In particular, if on \(M_B\) blocks the true \(q_y\) satisfies
\[
 g\operatorname{Var}_{q_y} f\le\sum_{B}E_{B,q_y}(f)+\varepsilon_y L^2,
\]
then the actual \(p_y\) satisfies
\[
 g\operatorname{Var}_{p_y} f\le\sum_B E_{B,p_y}(f)
       +\bigl[\varepsilon_y+(M_B+g)d_y\bigr]L^2.             \tag{A}
\]
Consequently the above entropy comparison suffices to transfer a genuine native reference gate on fixed \(16^4\) blocks, with vanishing mean defect under the actual finite-window pin distribution. If the criterion also calls for normalizing the defect to \([0,g]\), one may cap it at \(g\), using \(\operatorname{Var} f\le L^2/4\). This uses no uniform density floor or norm comparison of general unbounded test functions.

The Haar-cell construction can extend to fixed positive reference densities via TV instead of the specific Wilson modulus. At fixed pin, replace the free-link density by its product-cell conditional expectation relative to product Haar. This is a normalized law and its cell-block updates have an exact common vacuum. For nested generating cell partitions it converges to the reference density in Haar \(L^1\), by martingale convergence. Integrating the resulting TV over the actual pin distribution is justified by bounded convergence. Inequality (A) transfers a true cell-table variance gate with this extra TV charge. Its existence at fixed regulator does not supply a directed rate or a bound as cutoffs return. For the polynomial construction a new bound on the actual reference conditional fiber direction and its normalization is required. In particular, the bounded measurable local terms of \(\Phi-B\) need not have the Wilson plaquette Lipschitz or complex analyticity estimates. A constant-range description by itself is insufficient to justify them. A certified local oscillation bound on the reference action under product-cell rounding, or a certified integrated TV enclosure and a finite cell-table spectral bound in its own measure, is a concrete additional sufficient input.

An isolated Wilson patch can support a reference-law comparison test if an independently proved TV enclosure to the actual reference conditional is available on the **full common free-link space** with the actual pins. No such enclosure is implied by R552az, which compares to \(\exp(\Phi-B)\), rather than asserting a Wilson plaquette action at the native opening.

## 5. Finite connected row results and what remains

For a different strategy, R552star Section 7 reduces the side-16 gate to sixteen balanced overlapping splits if the actual worst conditioned angles have product \(\prod_j(1-\rho_j)>434927078912/2043524571361\), with vanishing defects. A common angle below \(0.092\) suffices. A geometry-matched certificate of the full exclusive-piece conditional-expectation norms, retaining their common conditioning data, could feed this split route directly. Mean TV errors again transfer the bounded variance inequalities obtained from those norms. The construction in R552scan is another way to prove the same quantitative gate without estimating all sixteen angles separately.

The finite ordinary Wilson one-corner row and the connected two-corner program can validate local conditional normalization, spin truncation and shared-interface treatment for such a future table. N38ja `972eb64e1` certifies its particular open link corner. It neither bounds the sixteen native split angles nor gives the full physical-block sweep norm. The explicit N40 shared-edge six-link character control demonstrates why multiplication of isolated corner tables loses mixed channels. Its nonzero residual orthogonal to the separate invariant algebras must survive common-frame projection. R552star Section 8 also observes that a trial function gives an upper bound on an unrestricted variance gap, so successful tested rows or selected normalized correlations cannot certify that full gap. A connected full-space table with exterior changes and correct pin weights is a meaningful intermediate test. A finite window at one coupling and cutoff does not suffice for the ordered native returns.

Finally, the local gate supplied by the sweep enters the energy derivative part of R552star. It does not by itself prove the CMV7c Section 2 free-box premise, read with the overlapping form as corrected in R552ir (1.3)–(1.4). One still needs the one-sided residual-variance bound with subexponential growth of its tolerance-dependent constant in the free physical box size, or the stated terminal trajectory variance limit. Mean TV can transfer bounded conditional residual energies between nearby joint laws of the box and its future slab at a fixed box size. In (1.3) this costs at most \((1+C_{J,b}M_J)L^2\,{\rm TV}\) for \(M_J\) blocks, so it is harmless if that TV vanishes in the ordered returns at each fixed \(J\). The local entropy estimate above for a pinned patch does not prove such a joint approximation for a growing free box, and it does not prove the reference's free persistence bound. The R552az negative binary control and R552ir Gaussian controls make these distinctions necessary.

**Reviewed dependencies and scope.** R552scan (1)–(11) and Sections 4–5, R552scana (1)–(10) and Section 5, R552star Theorem 4.1 and Section 7, R552az (1)–(5), R552ir (1.1)–(1.4), CMV7c (5)–(8), and N40 Section 1 were read at the stated local pins or their inherited files. This audit verifies the conditional sweep reductions, not the underlying native-law comparison chain or a positive physical-mass estimate. No calculation of a new Wilson bound, no measurement, no hosted model call, and no master change was made.

