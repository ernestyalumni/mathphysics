# YM-CMV7e — Exact boundary marginal reduction for a local physical-cell gap certificate

## Proposed result

For a positive finite-range trial density on a physical patch, full-cell heatbath updates admit an exact boundary marginal reduction. All interactions between different cells can be assigned to a complete boundary layer of interaction width. Given those boundary variables, the interiors of the cells are independent, though their within-cell laws can be highly nontrivial. A lower gap certificate on only the boundary marginal controls the full physical-cell generator, with no discretization of interior variables.

This is an abstract paper criterion for the quantitative physical patch input of R552bg–bh. In the native setting it applies to the positive finite-range lower trial of the repaired log density, retaining actual conditional exterior pins and the established comparison to the actual patch law. No boundary weights or gap have been computed here. It does not supply the large-box persistence premise.

## 1. Exact boundary factorization

Let a finite patch be the union of disjoint physical cells C_i, i=1,...,m, with coordinate variables on each cell carrying a product reference measure. Fix any exterior pin data. Suppose its positive density relative to the product reference is proportional to the exponential of a sum of real bounded factors of support diameter at most R, with locally absolute sums. Include the complete physical read sets in this diameter, not merely the geometric core of a factor.

Define B_i as the variables in C_i with bases within interaction distance R of C_i^c, enlarged if needed for links and endpoint/support conventions. Write I_i for the remaining cell variables. Any factor that reads coordinates of two distinct cells reads only their boundary-layer variables: for every one of its sites inside a cell, the factor includes a site outside that cell and its diameter is at most R. A factor inside the patch that reads an exterior pin likewise reads only the boundary layer if that cell crosses the patch exterior. All factors wholly supported inside C_i may be assigned to that cell, irrespective of whether they also read some of its boundary-layer variables. Thus collecting the factors gives

    p(B,I) = Z^-1 H_ext(B) product_i H_i(B_i,I_i),

where H_ext depends on all boundary variables and the fixed exterior pins, and H_i is local to cell i. H's are positive bounded functions at the finite regulator, with the normalization constant included in Z. Harmless purely exterior factors cancel. Let

    Z_i(B_i)= integral H_i(B_i,I_i) d(lambda_{I_i}),
    w(B)= Z^-1 H_ext(B) product_i Z_i(B_i),
    mu_i(dI_i|B_i)=H_i(B_i,I_i) d(lambda_{I_i})/Z_i(B_i).

Then the probability law is exactly

    p(dB,dI)=w(dB) product_i mu_i(dI_i|B_i).                    (1)

The boundary reference measure is the product of the original boundary Haar measures. This factorization does not require uniform conditional densities or weak interaction at the boundary. It remains valid for discontinuous masks and component terms with full finite read sets. The within-cell interiors are not asserted to be independent of each other coordinate-wise; only the cells' interiors are independent conditional on the full boundary vector.

For the repaired finite-range native lower trial of R552ayr2, use the full diameter d_ref of Phi_R-B_R (plus any fixed endpoint read margins) in this construction. Its large-component and gas-share terms can be discontinuous, but their range is finite. Actual signed forced-gas densities prior to comparison are not assumed to admit this direct split. For a physical cell of side n and R<<n the boundary layer count is O(R n^3) in four dimensions, compared with O(n^4) full-cell variables. At the paid openings d_ref=e^{o(s)} and n of fixed positive physical length is of order e^s, so their ratio tends to zero.

## 2. Full physical-cell heatbath gap reduces to the boundary law

Let P_i be the conditional expectation given all full cells except i under (1), and let the block form be

    E_p(f)=sum_i ||f-P_i f||^2_{L2(p)}.

The conditional cell update first samples B_i from the boundary conditional w(B_i|B_{-i}), then samples I_i according to mu_i(.|B_i). This follows directly from (1): the interior densities of cells j!=i depend on their own B_j, not on B_i. In particular P_i leaves boundary-only functions invariant, acting on them as the corresponding boundary heatbath. If g(B) is a boundary test, its full energy and variance agree with those under w.

For any f in L2(p), split f=g(B)+k, where g=E[f|B] and E[k|B]=0. Self-adjointness of P_i implies the residual subspace orthogonal to boundary functions is invariant as well. Thus variance and every cell energy split into the orthogonal contributions of g and k. Given B, product tensorization on the interior measures yields

    Var_p(k)=E Var(k|B)
       <= sum_i E Var(k|B,I_{-i})
       <= sum_i E Var(k|B_{-i},I_{-i}) = E_p(k).

The second inequality is averaged monotonicity under the extra conditioning of B_i. Consequently if the boundary cell heatbath has a lower variance constant g_partial>0, the full cell heatbath has lower constant min(g_partial,1), with all interior dependence included. Conversely every boundary test is a full-state test, so the unrestricted full gap cannot exceed the boundary gap. If there is at least one nontrivial interior residual of one cell with conditional mean zero given its B_i, its energy-to-variance quotient is exactly one, giving the exact equality of gaps with min(g_partial,1). The lower bound does not require this last existence condition.

The same decomposition also supports a weak bounded-function boundary inequality. If

    g_partial Var_w(g) <= E_w(g)+epsilon osc(g)^2,

then min(g_partial,1) Var_p(f)<=E_p(f)+epsilon osc(f)^2, because osc(E[f|B])<=osc(f) and the residual estimate is exact. This proves a criterion for all bounded full-state tests. If the original seed only needs invariant tests, a full-state gap bound is a sufficient stronger claim.

## 3. Boundary discretization and density comparisons without discretizing interiors

Suppose a positive comparison tilde_w approximates the entire boundary law w, and define tilde_p by keeping all the original conditional interiors mu_i given B but replacing w by tilde_w in (1). The density ratio p/tilde_p equals w/tilde_w and TV(p,tilde_p)=TV(w,tilde_w), because the conditional interior kernel is common. Thus the multiplicative or TV weak comparisons in CMV7d can be applied to the whole patch by comparing only the boundary marginals. There is no need to approximate the within-cell conditional laws mu_i.

One can then use the finite-label partition of CMV7d on the variables B_i alone. A product-bin approximation to tilde_w with certified discrete weights gives the full boundary heatbath lower certificate through its exact residual tensorization. Combined with Section 2 this controls all full-cell degrees of freedom, first the continuous boundary residuals and then all interior residuals. For an unrestricted finite-state label certificate use the same matrix PSD inequality of CMV7d, on the labels of B_i, as the quantitative seed. The partition and interactions can depend on the fixed exterior data, but their comparison errors and lower constants must have the required uniform or averaged pin scope.

In practice the needed boundary density weights are determined by H_ext(B) and the local partition functions Z_i(B_i). A tensor contraction that rigorously encloses these partition functions across the relevant boundary configurations, and bounds the remaining direct boundary factor, can therefore supply the full density weights of this reduced problem. Interior partition contraction is fundamentally different from approximating a few observables. For example a uniform bound on the oscillation of log H_i(B_i,I_i) across a boundary bin, uniformly in I_i, also bounds the oscillation of log Z_i on the bin by the same argument of integrating a pointwise ratio. Discontinuous masks may instead require an integrated full boundary density TV comparison with the actual pin distribution. In either case a discrete heatbath lower bound for the complete boundary-label space is still required.

For actual physical-cell seed use the legal finite-range trial compared to the actual conditional patch law (R552bb/bg or R552ayr2). The finite-window comparison by TV gives a cost at most the number of updated cells plus the desired gap coefficient, times TV and oscillation squared, as in CMV7d (3), without requiring the actual signed gas to be exactly finite-range. Average over the actual specified pins. A full proof through these numerical criteria would need the density and spectral errors small enough through the required regulator returns.

## 4. A bounded validation task for tensor/recoupling implementations

Before attempting the large physical-cell problem, the following identity can be checked on a small discrete gauge or SU(2) quadrature fixture with two or more cells and explicit interaction range:

- Form the exact full cell heatbath matrix of a finite conditional patch, and its boundary marginal by exact summation of each interior partition Z_i(B_i).
- Form the exact boundary cell heatbath matrix. Predict equality of the full lower gap to min(boundary gap,1) whenever a nontrivial one-cell interior residual exists. Also verify the conditional update of a boundary-only test agrees with the boundary matrix on every state.
- Then perturb the boundary weights by a known multiplicative factor, and compare the exact full-state gaps and Dirichlet forms to the certified inequalities (2) in CMV7d and Section 3 here. Include an exterior pin configuration and tiny bin weights to check normalization.
- A CUDA or tensor code can accelerate the repeated Z_i(B_i) contractions, but a complete lower PSD certificate of the resulting boundary-label matrix (or rigorous alternate lower estimate) is a distinct computational task. A Lanczos candidate alone is an upper bound on the label gap.

This checks the reduction, not the physical SU(2) patch seed at the actual weak-coupling opening. No computation is registered or launched in this paper packet. Future measurements should commit their fixture geometry, predictions and independent reducer before execution as usual.
