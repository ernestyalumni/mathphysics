# Conditional integration for a four-dimensional Wilson boundary force

The [boundary covariance test](YM-R28-boundary-covariance.md) uses a signed product W of two forces on independent slab interiors. Even with small average dependence between boundaries, the individual force fluctuations can be extensive. On a genuine even spatial torus one can integrate a different group of middle links for each piece of the left force. At fixed spatial volume and β tending to zero this removes all off-diagonal edge noise at leading order.

## The actual slab and its conditioning

Use a two-slice slab, b=2, with even spatial side L≥2 and E=3L³ oriented spatial links. Given the outer endpoints and interpolation parameters (s,t), change variables by the gauge at every middle vertex so that the first temporal layer becomes identity. Product Haar invariance preserves the middle links z_e and the remaining temporal site links h_v as independent prior coordinates. Write A_e=u_e−x_e, B_e=v_e−y_e for differences of unit quaternions in the ambient real vector space. Let L_e=x_e+sA_e and R_e=y_e+tB_e be their affine combinations. The tilted Wilson log weight up to boundary constants is

    β [Σ_spatial faces Re z_face + Σ_edges z_e · (L_e + S_e R_e)],
    S_e w = h_source(e) w h_target(e)⁻¹.

Here Re is the unit-quaternion scalar part. The two forces are X=βΣ A_e·z_e and Y=βΣ z_e·S_e B_e. The temporal change of variables is common to all four endpoints. The sign and placement of both endpoint gauge actions matter.

Color an edge of direction μ by μ and the parity of the sum of its other two spatial coordinates. The two μ-edges of any spatial plaquette have opposite parity, including across the periodic seam for even L. Each of the six colors occurs at most once in any plaquette. Conditional on the temporal links and all middle links outside one color, its links are therefore independent tilted Haar quaternions. The vector field at a retained edge is the sum of its ordinary magnetic staples and the displayed exterior field, multiplied by β. A spatial one-site torus has repeated incidences and needs its own treatment.

For the conditional density proportional to exp(v·z), let r=|v| and A=I₂(r)/I₁(r). The mean is A v/r. The covariance has transverse eigenvalue A/r and longitudinal eigenvalue 1−3A/r−A². These follow by differentiating the radial log partition log(2I₁(r)/r); the second formula also follows from |z|=1. At r=0 the mean is zero and all four covariance eigenvalues are 1/4. Ordinary positive Bessel-series evaluation suffices at the registered test couplings.

Write X_C for the contribution of one color and let mX_C, mY and c be its conditional mean forces and within-replica covariance Cov(X_C,Y). The latter is the sum of the one-link covariance contractions over C. In each of the two draws obtain these means by holding its own complement fixed. Define the observer

    V = Σ_C [(mX_C,1−mX_C,2)(mY₁−mY₂) + c₁+c₂].

Each mY includes the unchanged observed contribution outside its own color. Compute it by subtracting the observed color contribution from the total and adding the conditional color mean. The algorithm needs only a constant number of operations per edge for the fixed four-dimensional lattice, including four spatial plaquette staples per oriented edge and the two boundary-layer fields.

**Kernel-checked identities.** Splitting the left force lets each product use its own conditional law while preserving the sum of their integrals. The two-replica product for different conditional laws needs both within-replica covariances. The same two configurations can be used for all six terms. These statements are `YMFormal.split_conditional_observer` and `YMFormal.distinct_bridge_force`. The identification with the Wilson action and the moment formula above are on paper. No general variance ordering for the sum of six different conditional expectations is assumed. [Lean](../formal/YMFormal/ColorObserver.lean) · [Prospective design](../ledger/evidence/YM-R29/design.md).

## Exact leading variance at the Haar point

**Conjectured derivation, pending independent program review.** Take β→0 at fixed E with the outer spatial gauges in their original unfixed law. Both original outer configurations, both interiors and the endpoints of each short path then have independent Haar link priors. Bounded finite-volume densities converge to Haar, and the observables after division by β² are bounded uniformly at fixed E. This justifies taking the limit of the first two moments. Let S_{je} denote the remaining temporal-link rotation of replica j. The limiting observations are

    W₀ = [Σ_e A_e·(z₁e−z₂e)] [Σ_f B_f·(S₁fᵀ z₁f−S₂fᵀ z₂f)],
    V₀ = (1/4) Σ_e A_e·(S₁e+S₂e)B_e.

In V₀ every conditional left mean vanishes. Only the within-replica covariances on the same edge survive. A_e and B_f each have zero mean and covariance I₄/2. All A and B variables are mutually independent across edges and replicas of the original outer paths. This immediately gives zero means. For W₀² integrate out A and B first. The result is one quarter times the sum over e,f of |z₁e−z₂e|² |S₁fᵀz₁f−S₂fᵀz₂f|². Given all the z, the temporal average of the second factor is 2. The temporal variables of the two replicas are independent and each edge has distinct ends, so the one-edge rotation has mean zero. The remaining z average of the first factor is also 2. Independence across neighboring rotations is unnecessary. Thus Var(W₀)=E².

For V₀² the A,B average eliminates all cross-edge terms. Each survivor is the squared Frobenius norm of S₁e+S₂e divided by 64. The two orthogonal four-dimensional matrices are independent and individually have mean zero, so the expected squared norm is 8. Consequently Var(V₀)=E/8. The predicted standard deviation ratio at fixed E is √(8E). At L=2 it is √192. The calculation does not commute the limits in coupling and volume. Neon independently derived both constants and identified the distinct-endpoint condition.

## Checks and decision

**Reproduced deterministic controls.** Direct Wilson plaquette changes with an entire color changed at once agree with the staple action at L=2 and 4. Independent positive Haar quadrature in Hopf coordinates checks each conditional mean, covariance and normalization and both-replica readouts. The maximum conditional-observer differences were below 7×10⁻¹² on the registered fixtures. [Implementation](../ledger/evidence/YM-R29/color_control.py) · [Control table](../ledger/evidence/YM-R29/controls.tsv).

**Exploratory statistics.** The finite-coupling pilot targets variance on 2³×4, drawing full periodic Wilson fields and the tilted interiors by independent rejection. Its two decision checks are standard-deviation reduction and agreement of the raw and color-split means at matched endpoints. One registered paired comparison missed its gate. A subsequent diagnostic reconstructs staple fields from explicit positive and negative quaternion basis probes, and resamples each complete color. It tests the conditional mean given fixed complements. The original paired decision stands. [Finite-coupling registration](../ledger/evidence/YM-R29/finite-coupling-design.md) · [Finite pilot](../ledger/evidence/YM-R29/finite_pilot.py) · [Post-result diagnostic](../ledger/evidence/YM-R29/conditional-audit-design.md).

For short period four, the F03 one-short-side rectangle would have spatial side eight. The present even boxes test the geometry and variance of the instrument. A physical weak-coupling bound would still require a controlled expectation over the entire Wilson ensemble at growing cutoff and bounded physical length.

**Independent exploratory replication.** The fixed 32-seed follow-up reproduced the standard-deviation reduction on both workers. Its prespecified interval for split minus raw included zero and extended beyond the equivalence margin. This leaves the aggregate equivalence question unresolved at that precision. [Preregistration](../ledger/evidence/YM-R29/replication-design.md) · [Offline reducer](../ledger/evidence/YM-R29/replication_report.py).
