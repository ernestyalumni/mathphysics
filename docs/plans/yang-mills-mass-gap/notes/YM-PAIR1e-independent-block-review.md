# Independent review of the PAIR1e parity comparison

**Verdict. Accept the two-block implication** in `YM-PAIR1e-local-exposure.md`, lines 74–87, at `93378e89e4127077fe88f0a28b9e88bcb30e16c3`, conditional on the row hypotheses at line 74. Below is an independent proof for compact continuous coordinates. **Source-claims** for the decimated path geometry and its uniform two-row correlation estimates. Same-family paper review.

## A conditional two-row estimate

Fix the spatial exterior and work in the Hilbert space of the retained row law. Write P_i for conditional expectation given all rows except i, and D_i = I−P_i. At each pin of all but i,j, the two centered single-row spaces have isometric embeddings U,V. Write C = U*V. Its norm is the unsquared conditional maximal correlation, bounded by m_ij, with m_ij = R_n on path edges and zero otherwise. The estimate needed for any h is

    Re ⟨D_i h,D_j h⟩ ≥ −m_ij ‖D_i h‖ ‖D_j h‖.

Here is a proof including the possible component of h depending jointly on both rows. Remove the conditional constant. Since ‖C‖<1, the sum of the single-row spaces is closed: ‖Ux+Vy‖² ≥ (1−‖C‖)(‖x‖²+‖y‖²). Decompose h = Ux+Vy+w with w orthogonal to both ranges. The residuals of the first two terms are (I−VV*)Ux and (I−UU*)Vy, up to the naming of i and j. Their inner product is −⟨x,C(I−C*C)y⟩. Their norms are ‖(I−CC*)^(1/2)x‖ and ‖(I−C*C)^(1/2)y‖. The intertwining of the two square roots with C follows by polynomial approximation. Hence the absolute cross term costs at most m_ij times the product of these norms. The two residuals of w both equal w and contribute +‖w‖². This gives the lower estimate on each fiber, and integration with Cauchy–Schwarz gives the displayed estimate in the retained marginal. In particular for an independent conditional pair the two conditional projections commute.

## Passing to the parity blocks

Set A = Σ_even D_i, B = Σ_odd D_i, and let E_A,E_B be their support projections (orthogonal complements of their kernels). The even summands commute since distinct even rows are nonneighbors; the odd ones do also. Consequently ‖Ah‖² ≥ Σ_even ‖D_i h‖², and likewise for B. Let J be the even-by-odd rectangle of the comparison matrix and put c = ‖J‖. Summing the preceding cross estimates with the two vectors of nonnegative residual norms gives

    Re ⟨Ah,Bh⟩ ≥ −c ‖Ah‖ ‖Bh‖,
    ‖(A+B)h‖² ≥ (1−c)(‖Ah‖²+‖Bh‖²).

For w=(A+B)h, pair with any f. Apply Cauchy–Schwarz to ⟨E_A f,Ah⟩+⟨E_B f,Bh⟩ to bound |⟨f,w⟩| by ‖w‖ times [(‖E_A f‖²+‖E_B f‖²)/(1−c)]^(1/2). The range of the bounded self-adjoint A+B is dense in the centered space: its kernel consists of functions measurable off every individual row, hence constants under the equivalent product Haar law. The same coordinate-intersection argument identifies ker A with all odd-row functions and ker B with all even-row functions. One can check these intersections using commuting coordinate averages in the equivalent product measure. Taking the supremum over unit vectors in the dense range proves

    (1−c) Var(f) ≤ ‖E_A f‖²+‖E_B f‖².

The right side is twice the Dirichlet form for the uniformly chosen parity update. Thus the gap is at least (1−c)/2. Equivalently the two centered block-conditional projections have sum of norm at most 1+c. The addition operator on the direct sum of their ranges has Gram matrix with identity diagonal and off-diagonal block equal to their cross inner-product operator. Its squared norm is one plus the latter's norm, so block maximal correlation is at most c (the trivial zero-range cases also satisfy the bound). These arguments require neither singular-value attainment nor finite row alphabets.

## Constants, lift and scope

In parity order the precision comparison has identity diagonal blocks and off-diagonal blocks −J,−J*. Its Schur complement on the even block is I−JJ*, and the normalized off-block norm is c. The symmetric path adjacency has top eigenvalue 2 cos(π/(h+1)) for h retained rows, so c ≤ 2R_n. In particular c ≤ 512/625 at stride eight under the supplied row bound. This gives the stated gap 113/1250. On the larger fixed-exterior Hilbert space both block expectations kill the orthogonal complement of the retained marginal, so the same lower bound applies when all latent variables are resampled in the prescribed update.

## Primary-source check

I checked Leake and Li, arXiv:2611.05228, PDF SHA-256 deffeeafbf07445b6d9cc36264d2da5314cf5f1cbc0e4cda45f86285d5682bcd. Theorem 3 (§1.2) assumes constant single-site Glauber invariants and the pinned two-site gap bound for a nonnegative symmetric zero-diagonal comparison A with largest eigenvalue below one. Lemma 13 identifies the two-site gap as (1−r)/2 and r as the angle after removing the shared projection. The proof works on L² spaces with regular conditional distributions. Compact finite products of quaternion row spaces are standard Borel, and the positive density defines conditional versions at every pin. Eigenvalue attainment is unnecessary.

In §3.3 Theorem 21 uses Hilbert direct sums of projection ranges and their pair intersections. The strictly positive comparison controls the inverse Bochner operator in the projection-norm estimate; §3.4 applies this estimate to conditional residual projections and divides the resulting block energy by the number of uniformly chosen blocks. In the authors' notation the index union T is the *entire already-decimated site set*, so C=((M⁻¹)_T)⁻¹=M=I−A with no further marginal elimination. For this bipartite partition D=I and H=A. The explicit two-block expression in §1.4 therefore gives ‖J‖. Remark 22 illustrates use for continuous O(N) spins. Its model-specific pair estimate is unnecessary once PAIR1e supplies the pinned row bounds.

**Not checked.** I checked the cited theorem and the proof steps used in this specialization. I did not reprove its general proper-subset operator Schur comparison, audit the Wilson geometry supplying line 74, perform a measurement, or remove the exterior conditioning. The result is a conditional dynamics gap and leaves the physical mass-gap question open.
