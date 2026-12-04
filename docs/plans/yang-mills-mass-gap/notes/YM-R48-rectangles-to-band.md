# From original Wilson rectangle ratios to the selected Minkowski band

**Kernel-checked conditional theorem at the pinned Wilson revision.** Fix a positive integer physical length $L$, a mixed hierarchy produced by the original ordered Wilson family, and an attached selected Minkowski theory satisfying the original construction's regularity and attachment hypotheses. A single condition on original scalar partition functions then implies that its energy projection on $0<E\le b$ vanishes for every $b<\log(45/44)/L$.

## The remaining physical estimate

At regulator $i$, let $M_i$ be the number of lattice steps per physical unit, $b_i=L M_i$, and $N_i$ the side of the four-dimensional cube. For every $\delta>0$, require indices *frequently in the original ordered mesh–volume filter* such that $\beta_i\ge0$ and for some integer $j\ge0$,
$$N_i=2\,2^j b_i,\qquad A_j=(44/45)^{2^j}/44,\qquad (3 A_j)^2\le\delta,$$
$$\operatorname{Re}\!\left(Z_i(2^j b_i,N_i,N_i,N_i)^2/Z_i(N_i,N_i,N_i,N_i)\right)-1\le2 A_j.$$
Here the shorter side is temporal, $Z_i$ is the R37 rectangular integral assembled from the original slice action and Haar laws, and both integrals use exactly the same bare coupling. Frequency means every eventual set in the ordered hierarchy contains one of the indicated boxes. A set of successful boxes obtained outside that filter does not satisfy the premise. R25 supplies an appropriately dyadic period choice. Establishing the ratio estimate along the selected family remains open. Relating the generic F03 four-direction recursion to every needed original unequal rectangle is a distinct route toward this premise.

## Why the projection follows

For a given finitely supported linear combination, first fix every smooth elementary source and the positive-time shift $2L$. Select a common physical source width and reflected test for each ordered pair before choosing any mesh or quadrature. R44 brings their periodic first, second and fourth moments within $\epsilon$ of these fixed continuum values on an eventual set. Intersect that set with the frequent rectangle conditions. R43 supplies a spectral basis on sufficiently fine quadrature with full excited weight at most $\epsilon$ and every $b_i$-step excited ratio at most $44/45$.

R46 bounds the squared error in each elementary vacuum mean by the full excited weight times its original periodic self-pair. For each ordered pair it uses the original reflected four-source observable. Their continuum comparison values are fixed finite numbers, so their real parts are uniformly bounded on this selection. The same source matrices and same leading label occur in every entry. R45 then passes the coherently centered inequality to the original scalar source integrals, even as the dimension and vacuum change. R30 applies that estimate to the original attached spectral projection. The zero-energy vacuum itself is outside the specified interval. The theorem uses a strict upper endpoint condition; no statement at equality is obtained here.

**Verification.** A single offline Docker replay checked 131 declarations in the pinned Lean 4.32 project and its dependencies. The concluding declaration is `YM.EveryPhase.boundary_band_from_rectangles`. The receipt lists only propositional extensionality, classical choice and quotient soundness. Run `python3 ledger/evidence/YM-R48/verify.py <built-pinned-checkout>` from the plan directory. [Kernel receipt](../ledger/evidence/YM-R48/lean-audit.txt) · [Finite-to-continuum construction](../ledger/evidence/YM-R48/SelectedRows.lean) · [Projection statement](../ledger/evidence/YM-R48/RectangleBand.lean).

[YM-O09](YM-O09-seed-on-original-construction.md) specializes the conditional rectangle theorem to the original `Spec.Final` theory and its `Almanac` using `final_band_from_rectangles`. The frequent rectangle premise remains an input.
