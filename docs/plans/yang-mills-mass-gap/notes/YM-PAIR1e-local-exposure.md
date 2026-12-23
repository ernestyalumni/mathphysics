# YM-PAIR1e. Local time windows for the exposed Wilson variance

## Result

1. The established two-spin bound in R133 improves the benchmark three-spin endpoint correlation in PAIR1b to less than \(549/1189<0.462\).
2. For any coupling, the variance exposed by freeing columns across a full open arc is controlled from both sides by the variance exposed in a shorter interval. At \(\beta\le12/5\), cutting eight steps away on either side retains more than \(69/100\) of this variance. This comparison requires no lower bound on the initial variance.
3. For the same conditional column law, two alternating sets of retained time slices give a block heat-bath gap at least \(113/1250\) at stride eight in this range. Each resampled time interval contains fewer than sixteen spatial rows. This uses the block theorem of Leake and Li after marginalization to a sparse grid.

## Labels

**Independent paper reviews accepted the conditional results** at `93378e89e`. The spatial exterior and the issued-law exposure budget remain essential. No measurement or priority claim.

The same-family geometry review `09f786479` checked §§1–3, including the boundary conventions below. The separate source review `26c59b062` verified the Leake–Li specialization in §3 and includes the standalone proof `c0c681840` on continuous row spaces. The earlier column and temporal integration arguments were reviewed at `54a33838e` and `90164ab23`, respectively.

## Evidence and provenance

The pair input already appears in R133, “A two-spin consequence,” at d7ffb3e73 via R136 (2). See also Jonathan Leake and Anqi Li, [Beyond the Bochner Method: Optimal Spectral Gaps for Block Dynamics of Spin Systems like the O(N) Model](https://arxiv.org/pdf/2611.05228), Lemma 23. I checked Lemma 23, Theorem 3 and its two-block formulation in §1.4. The independent PAIR1 approach and the chord refinement in PAIR1b yield weaker two-spin estimates. For the earlier spherical tilt and Bessel inputs, see the provenance correction to PAIR1 at 5b53c72e3, including the attribution to Bhattacharjee, Bhattacharya and Lockwood, Hexagon 2610.00341v4, Appendices I and J.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show d7ffb3e73:"$N/YM-R133-periodic-transport.md" | sed -n '79,83p'
git show d7ffb3e73:"$N/YM-R136-ball-transport.md" | sed -n '1,22p'
git show 5b53c72e3 | tail -20
git show 179b550f1:"$N/YM-PAIR1b-time-columns.md" | sed -n '38,49p'
git show f1db012b5:"$N/YM-PAIR1d-temporal-islands.md" | grep -nE '^#|tag'
~~~

### 1. One-sided reweighting of the pair estimate

Write \(r\) for maximal correlation and \(q=r^2/(1-r^2)\). For a pair \(x,y\) of unit quaternions with arbitrary linear fields and interaction \(\beta x\cdot Oy\), O orthogonal, R133 gives \(r\le\beta/4\) for nonnegative coupling. In brief, each conditional prediction multiplies chordal Lipschitz seminorm by at most \(\beta/4\), by R136 (2). The centered singular functions for a nonzero top singular value have Lipschitz representatives by the smooth positive kernels and compactness. Applying both contractions gives the result. Thus \(q\le9/16\) up to \(\beta=12/5\).

Under reweighting of a joint law by \(w(y)>0\) of range ratio at most M, the conditional law of x given y is unchanged. For any nonconstant \(f(x)\), the explained variance of the conditional mean increases by a factor at most \(\sup w/Ew\) by minimizing over constants. The expected conditional variance retains at least a fraction \(\inf w/Ew\). Taking the supremum of the ratio over f gives
\[
                            q_{\rm new}\le M q .                   \tag{1}
\]
This estimate uses a weight on just one side.

Take the three free spins \(x,y,z\) of PAIR1b (2) with arbitrary linear fields and \(119/50\le\beta\le12/5\). Integrating z produces one factor \(Z(|b_z+\beta y|)\), after rotating coordinates. By PAIR1b (1) its log is an affine function of y plus a residual between 0 and \(21/50\). Absorb the affine function into the middle field. Apply (1) to the residual with \(M\le e^{21/50}<61/40\). Thus the actual \(x,y\) odds are below \(549/640\), and so are the \(y,z\) odds by reversing the path. Since the endpoint prediction factors through y, the unsquared endpoint norm obeys
\[
              r(x,z)<549/1189,\qquad
              1-r(x,z)^2>1-(549/1189)^2>39/50.                  \tag{2}
\]
This upgrades the exactly-three-time loss in PAIR1b with temporal links fixed. It does not handle a nonlinear endpoint message or the free temporal links in PAIR1d. The next two sections use the all-coupling diameter bound instead.

### 2. Truncation in time

Fix the PAIR1d exterior B. Spatial links in a set A with no common spatial square are free throughout the open time interval T. The temporal variables left free satisfy the separation condition of PAIR1d §1 in each slab. After temporal integration the free spatial rows \(S_j=(x_{e,j})_{e\in A}\) form a positive Markov path with independent columns given B. This includes the single-column case with every temporal link free and the six or nine parallel classes with free tail links. All assertions hold also with all temporal links fixed. The probe and old readings are functions of B.

Let \(F\) depend just on B and row \(S_i\). Write \(\operatorname{Var}_B\) for variance in this fixed conditional law. Put
\[
 R_n=\left(\frac{Z(2\beta)-1}{Z(2\beta)+1}\right)^{\lfloor n/2\rfloor}
               (\tanh\beta)^{n\bmod 2},\qquad
 Z(u)=\int_{S^3}e^{u x_1}\,dx .
\]
This is nonincreasing in n since the two-step factor is at most \(\tanh^2\beta\). In any subinterval with arbitrary positive **per-column** endpoint weights, the maximal correlation of two rows n steps apart is at most \(R_n\). Indeed PAIR1d (3)–(5) give this on each column and the product estimate follows by the orthogonal expansion over subsets of centered coordinates. Fixing a row on either side of the subinterval produces exactly such weights.

Take cuts at \(i-l\) and \(i+r\), with \(l,r\ge1\) and both cuts in T. Let \(B'\) additionally reveal all selected spatial links outside the strictly intervening interval, including both cut rows. It can also reveal the formerly free temporal layers outside the l+r slabs **between** the cuts. Keep the original free temporal variables of those l+r slabs, including the two slabs immediately incident to the interior at the cuts. Then
\[
 \boxed{\quad
 (1-R_l^2)(1-R_r^2)\operatorname{Var}_B F
 \ \le\ E_B\operatorname{Var}(F\mid B')
 \ \le\ \operatorname{Var}_B F .\quad}                            \tag{3}
\]
The exterior of the cut rows supplies no additional information on the interior given the two rows and B. This follows before integration from the slab decomposition, since each temporal variable belongs to just one slab. Thus for the left side it suffices to condition on the two rows. Observing the right cut alone leaves at least \(1-R_r^2\) of the variance on average. At each value of that observation, the left part remains a product of paths with changed right endpoint weights. Observing the left cut then leaves at least \(1-R_l^2\) of the remaining variance on average. The upper estimate follows by conditioning. If a cut would extend past T, retain the original end, including any free temporal variables in its boundary slab, and omit that cut’s factor.

In particular \(R_8\le(4/5)^4\) at \(\beta\le12/5\) by PAIR1b §4, so the retained fraction with both cuts is at least \([1-(4/5)^8]^2>69/100\). The resulting free spatial interval has fifteen rows. This is a relative comparison, including for arbitrarily small conditional variance. It does not make the variance of F given B comparable to its variance without B.

For the spatial score \(g_i\) and actual mixture of PAIR1b §5, integrate (3) over B and the CL brackets to get
\[
         (1-R_l^2)(1-R_r^2)V_i(B)\le V_i(B')\le V_i(B).             \tag{4}
\]
The original score is held fixed, without recomputing it in the smaller interval. One may therefore certify a lower bound on full exposure by a shorter conditional integration. This still requires averaging with the true law of the pins and computing the original score. For a running coupling one can instead use PAIR1b (6) with target \(0<\eta<1\) for each cut to retain at least \((1-\eta^2)^2\). The window size and its fit in physical units must be paid at the issued cutoff.

### 3. A conditional block gap without a path-length factor

At fixed B retain rows on a regular time grid of stride n starting at the first row of T and continuing up to the last available grid point. Suppose \(R_n<1/2\) and there are at least two retained rows. Use their marginal law as a spin system with **one site per retained row**. Nonadjacent retained rows are independent upon pinning all other retained rows. Adjacent retained rows in that conditional law have correlation at most \(R_n\) by the same subinterval argument, uniformly in the pin values. The marginal has a positive continuous density with respect to product Haar on a finite compact space, so the single-row Glauber kernel has only constants as invariants. For example, zero energy gives constancy in each coordinate almost everywhere under the equivalent product law.

For h retained rows take the comparison matrix
\[
      M=R_n\,\operatorname{Adj}(P_h),\qquad
             \lambda_{\max}(M)\le2R_n<1 .
\]
This M is the matrix called A in Leake and Li, Theorem 3. Their two-site condition holds by the conditional maximal correlation bounds (equivalently the two-site random-update gap is at least \((1-M_{jk})/2\)). Use the partition into even and odd **grid indices**, covering all retained rows. The precision comparison is \(I-M\), whose diagonal blocks for this partition are identities. Thus the normalized off-block comparison of that theorem is M up to reordering. The two retained groups have maximal correlation at most \(2R_n\), and the random two-block update has gap at least
\[
                          (1-2R_n)/2.                            \tag{5}
\]
At stride eight in the benchmark range this is at least \(113/1250\).

Lift this update to the complete conditional system by keeping only one of the two groups at random and resampling everything else given B and that group. The same bound holds, including for functions of the free temporal variables. Indeed on centered functions the two conditional expectation projections have range angle controlled by the same maximal correlation. The addition map from the direct sum of their ranges has squared norm at most \(1+2R_n\) by expanding the squared norm and using the correlation bound. Its product with its adjoint is the sum of the projections. This proves (5) for their average on the full space. Equivalently, functions orthogonal to the retained marginal contribute zero to both projections.

Between consecutive kept rows lie \(2n-1\) free spatial rows. At the ends there are at most \(2n-1\), by the grid construction. Given the kept rows and B, these intervals can be resampled independently with the temporal layers of their incident slabs. If the first or last row is kept, the corresponding end interval has zero free spatial rows. Still draw any free temporal variables in that boundary slab. Draw free temporal layers wholly outside T as separate factors with both spatial neighbors fixed. This is a statement about an exact conditional update. A temporal layer can itself contain a large interacting component. There is no claim of low computational cost for producing that exact sample.

For comparison, on a full four-dimensional Wilson torus of sides at least four, each link meets six squares with three distinct other links per square. The raw comparison matrix obtained by using \(\beta/4\) on all these neighbors has row sum \(18\beta/4\), which exceeds one at the benchmark. The conditional path application does not establish a block gap on that full graph.

## Not done / not checked

**GAP:** Neither (4) nor (5) releases the spatial pins. There is no absolute lower bound here on the short-window exposure of the original scores or proof of the PAIR1b (10) criterion. No continuum gap follows.

## Resume here

Use (4) to compare candidate local estimates on the same score with the same spatial exterior. The required budget is for sufficiently late issued periods and then all sufficiently late cutoffs there. Take the cutoff return first, followed by the same outer return. For interacting spatial regions the needed input is a new estimate on joint row dependence or on the conditional variance lost to their spatial exterior.
