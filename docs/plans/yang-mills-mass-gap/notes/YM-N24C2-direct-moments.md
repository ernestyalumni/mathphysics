# YM-N24C2 — Marked residuals and direct charge/exterior moments

## Motivation

The positive paired-transfer proposal YM-N24C uses global residual norms and leading singular-value bounds. Two important numerical failures can occur before any geometric limit: a small residual formed as the difference between two large contractions, and a tiny second-state weight formed by subtracting nearly equal ordinary and twisted/exterior traces. Here are alternative exact contractions. They have a transparent error budget but can still be expensive.

## 1. Residual by marked omitted bonds

Let a periodic matrix-product operator \(A\) have local tensors \(a_i(u_i,v_i)\) interpreted as matrices from the right auxiliary bond to the left one. A physical matrix element is the trace of their ordered product. Let \(U_i\) be the isometry for the bond after site \(i\), with \(P_i=U_iU_i^*\) and \(Q_i=I-P_i\). Use the auxiliary indices modulo the number \(L\) of sites. The compressed operator represented by \(\widetilde a_i=U_{i-1}^*a_iU_i\) has entries

\[
 B_{u,v}=\operatorname{Tr}\bigl(a_1P_1a_2P_2\cdots a_LP_L\bigr).
\]

Insert the projectors one at a time in the fixed cyclic order beginning after site 1. Then \(A-B=\sum_{\ell=1}^L E_\ell\), where a marked term has entries

\[
 (E_\ell)_{u,v}
 =\operatorname{Tr}\bigl(a_1P_1\cdots a_{\ell-1}P_{\ell-1}
                    a_\ell Q_\ell a_{\ell+1}\cdots a_L\bigr).     \tag{1}
\]

This is a telescoping identity of full operators, not a local discrepancy estimate. The chosen seam of the ordering is fixed. For exact symmetry intertwiners, all marked operators commute with the same physical sectors as \(A\) and \(B\). If \(Q_i=V_iV_i^*\) with \(V_i\) the orthogonal omitted-column isometry, the marked tensor contraction can use \(V_i\) directly. This avoids subtracting \(A\) and \(B\) from one another. Even if the numerical columns are exact dyadic entries with imperfect orthogonality, (1) holds with \(P_i=U_iU_i^*\) as written. To use omitted columns in this case, include \(R_i=I-U_iU_i^*-V_iV_i^*\) and split the marked term into a \(V_iV_i^*\) insertion and a separate \(R_i\) insertion. Omitting \(R_i\) would require exact orthogonal completeness.

For any physical sector \(\Pi\), the triangle inequality gives
\[
 \|A-B\|_{2k,\Pi}
 \le\sum_\ell
 \Bigl(\operatorname{Tr}_{\Pi}(E_\ell^*E_\ell)^k\Bigr)^{1/(2k)}.   \tag{2}
\]
This is also an upper bound on the operator norm error in that sector. It supplies an ordinary moment interval for the YM-N24C reader: for upper enclosure \(u_{\ell,k}\) of each marked moment, set
\[
 h_{\Pi,k}^{+}=
 \left(\sum_\ell \operatorname{root}_{2k}^{+}(u_{\ell,k})\right)^{2k},
 \qquad h_{\Pi,k}^{-}=0.                                         \tag{3}
\]
The roots in (3) are directed upper bounds. Include any separate \(R_i\) marks. This formula uses positive moments of individually marked operators and avoids exact equality requirements between two large trace sums. An MPO error defined by the factor B's auxiliary truncation has exactly this form. It does not require the factor \(B\) itself to be positive.

In general, removing the preceding \(P_i\) from a marked residual does not upper-bound its norm. A scalar physical example with \(L=2\), \(P=\operatorname{diag}(1,0)\), \(Q=I-P\), \(a_1=\left(\begin{smallmatrix}0&0\\1&1\end{smallmatrix}\right)\), and \(a_2=\left(\begin{smallmatrix}0&1\\0&-1\end{smallmatrix}\right)\) has \(\operatorname{Tr}(a_1a_2Q)=0\) but \(\operatorname{Tr}(a_1Pa_2Q)=1\). Also the different marked operators need not be orthogonal in Hilbert–Schmidt inner product. With scalar physical dimension and both \(a_i\) equal to the 2-by-2 all-ones matrix, the two terms in (1) are 2 and 1, whose squared norm of the sum is 9 while their squared norms sum to 5. Therefore keep the sum of norms in (2), unless a separate valid orthogonality theorem is proved.

## 2. Charge moments by direct parity accumulation

Suppose a physical basis on a product of finite local Hilbert spaces has an Abelian charge \(q(u) \in G\) obtained by multiplying the local labels \(q_i(u_i)\) in a finite Abelian group \(G\). For an operator \(C\) represented as an MPO, write
\[
 M_i(g)=\sum_{u_i:q_i(u_i)=g} c_i(u_i,u_i).
\]
Start with auxiliary matrix \(S_0(e)=I\) and \(S_0(g)=0\) for \(g\ne e\). Form the recurrence
\[
 S_i(g)=\sum_{h\in G} S_{i-1}(gh^{-1})M_i(h).
\]
Then \(\operatorname{Tr}S_L(g)\) equals the trace of \(C\) in the fixed-charge subspace, by grouping all physical basis rows by their charge. The original auxiliary indices still have their periodic trace closure. The charge accumulator has its identity initial state and specified target final state.

For \(G=\mathbb Z_2\), the recurrence tracks even and odd parity separately. Thus for \(C=(B^*B)^k\) or \(C=(E_\ell^*E_\ell)^k\), each charge moment can be contracted directly without forming the difference of an untwisted and parity-twisted trace. The exact diagonal expectations in the full physical basis are nonnegative because \(C\ge0\), even when some intermediate tensor entries have signs. A rigorous numerical implementation still requires enclosing the signed local contractions.

For SU(2) binary center flux this construction can use the three dual-cut parity labels of each link representation, with product in \((\mathbb Z_2)^3\). Exact gauge projection must be built into \(C\) or inserted along the closure if the basis initially spans the unprojected space. Since the center charge is diagonal in spin labels and commutes with physical gauge projection, tracing \(C\) with that projection gives the required physical charge moment. Other gauge constraints or entangled local coordinates may require a different charge implementation. A comparison of direct charge accumulation to the Walsh formula is an independent arithmetic check, not an equivalence between unprojected and physical spaces.

## 3. Exterior moments from direct antisymmetry

For any finite positive operator \(M=B^*B\), the YM-N24C second-state certificate uses
\[
 x_k=\operatorname{Tr}_{\wedge^2\mathcal H}(\wedge^2 M)^k
     =\frac{(\operatorname{Tr}M^k)^2-\operatorname{Tr}M^{2k}}{2}.    \tag{4}
\]
The subtraction can be nearly complete when the vacuum dominates. On two copies of the product Hilbert space form \(C=M^k\otimes M^k\). Let \(S\) be copy swap, the product of local swaps \(S_i\). Then \(x_k=\operatorname{Tr}_{S=-1}C\). Indeed the eigenvalues of \(M\) are nonnegative and the antisymmetric pair of distinct eigenvectors \(a,b\) has eigenvalue \((\lambda_a\lambda_b)^k\).

For each site choose the orthonormal swap basis consisting of \(|u,u\rangle\) with label \(+\), and \((|u,v\rangle\pm|v,u\rangle)/\sqrt2\) for each \(u<v\), with labels \(+\) and \(-\). On the product of these bases the global swap eigenvalue is the product of site labels. Apply the direct parity accumulator of section 2 to the double-copy MPO in this physical basis, taking the odd sector. This evaluates (4) without subtracting two whole-system scalar moments. Every diagonal expectation in this local product swap basis is nonnegative because \(C\ge0\). Exact evaluation on rational matrix entries can use unnormalized \(|u,v\rangle\pm|v,u\rangle\) with a divisor 2 for each such local basis entry, so it needs no square roots.

For a selected physical sector \(\Pi\) commuting with \(M\), first insert \(\Pi\) on each copy and use \(C=(\Pi M^k\Pi)\otimes(\Pi M^k\Pi)\). Its trace on the global odd swap sector is the exterior moment of \(M|_{\Pi\mathcal H}\) since the complement contributes zeros. Gauge projectors on each copy also commute with the global swap. The preexisting sector projection and the global copy-swap eigenvalue can thus be imposed together. The individual replica charge labels need not commute with the local swap; the two charge projections can be inserted as an MPO before converting to the swap basis. Imposing incompatible single-site charge and swap labels directly would incorrectly restrict the exterior space.

The local swap change of basis can involve cancellations, and the doubled auxiliary tensor dimensions may be costly. This section removes scalar subtraction in (4); it provides no uniform efficient contraction or arbitrary depth error bound. Numerical upper/lower moment certificates still require directed arithmetic.

## 4. Proposed implementation extension

Add three optional producer paths to the YM-N24C weekend packet: (a) marked auxiliary complement residuals and the Minkowski bound (3), (b) direct global inversion-parity sums compared with ordinary/twisted traces, and (c) direct exterior trace via local antisymmetric labels, compared with the difference (4). Use the independently frozen exact dense reader first on two-site, two-state product controls. Then try the width-two degree-one O(3) fixture with fixed L and one or two powers. Stop before a dimension expansion exceeds the registered slot. Record directed lower confidence in the exterior and odd moments separately from the full trace. A nearly vanishing true sector weight may still be unresolved.

Standard tensor product, singular-value and Hölder/Minkowski identities suffice for these contractions. This is a numerical construction and error-budget proposal, not a mass-gap theorem or assertion of novel mathematical identities. Independent-family source review is required.
