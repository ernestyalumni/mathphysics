# A sufficient short-side purity estimate at fixed small bare coupling

**Conjectured for the continuous Wilson integral, with a paper derivation.** On the isotropic four-dimensional SU(2) Wilson rectangle, use the normalized plaquette trace in [−1,1] with coefficient β. The short period is n=2b, with b≥2, and the three transverse sides are 4b. Write E=3(4b)³ for the number of spatial links in a boundary slice. For 0<β<1/18 the proposed complete purity estimate is

    1 − P ≤ 36 E β² (18β)^(b−2) / (1−18β).

For each such fixed β the right side eventually falls below 1/46, sufficient for −log P≤1/45. Permuting the axes gives the same test on each isotropic short-side rectangle. The bare coupling on the pinned physical trajectory grows with refinement. This argument supplies no seed there. [Registered design](../ledger/evidence/YM-R32/design.md) · [Dyadic implication](YM-R21-wider-short-side-seed.md).

## Conditional laws

In the R28 interpolation, fix four boundary configurations and both interpolation parameters. Condition on all but one free interior link i. When another link j changes, let k count plaquettes containing both links. The oscillation in i of the change in log density is at most 4kβ. Boundary terms interpolate convexly between two values of the same plaquette, so their coefficients still sum to one. To compare conditionals, interpolate their log weights. The derivative of the mean of any test taking values in [0,1] is its covariance with the log-weight difference. For bounded real variables the covariance is at most one fourth the product of their ranges in absolute value, by Cauchy–Schwarz and the variance about each range midpoint. Integration gives total variation at most kβ, with total variation defined as the supremum over events. One may take Cᵢⱼ=kβ for i≠j and Cᵢᵢ=0. Each link has at most six incident plaquettes, each with at most three other free links. Thus ∑ⱼ Cᵢⱼ≤α=18β.

Let δⱼf be the largest oscillation obtained by changing only j. With m free links let Pₕ be one uniformly random single-link conditional update. In the term updating i≠j first change the test (cost δⱼf), then its conditional law (cost Cᵢⱼδᵢf). The term updating j loses all dependence on j. Consequently

    m δⱼ(Pₕ f) ≤ (m−1) δⱼf + ∑ᵢ Cᵢⱼ δᵢf.

Summing over j contracts the total oscillation by 1−(1−α)/m. The Wilson Gibbs measure is stationary for every one-link update by conditional integration. The global oscillation is at most the sum of the coordinate oscillations, using a finite coordinate-by-coordinate path. Thus Cov(PₕᵏX,Y) tends to zero. The loss of covariance in one update is the average of the conditional covariances, of absolute value at most ∑ᵢ δᵢ(PₕᵏX)δᵢY/(4m).

## Separation and constants

Use the distance from the right force support in the graph joining links in a common plaquette. Equivalently its distance from the right boundary's potentially active links suffices. Put pᵢ=24β α^dist(i)/(1−α). A single graph edge changes distance by at most one. On the support δᵢY≤24β, and off it δᵢY=0. Hence δᵢY+∑ⱼCᵢⱼpⱼ≤pᵢ. Multiplying the oscillation recurrence by pⱼ and summing pays for the covariance lost at each step. Telescoping to infinity yields |Cov(X,Y)|≤∑ᵢδᵢX pᵢ/4.

Each of the E left temporal plaquettes in the endpoint force difference has three free links. Its oscillation when one changes is at most 4β, giving ∑ᵢδᵢX≤12βE. A right link participates in at most six such plaquettes. Assign a spatial link its slice time and a temporal link its midpoint time. Adjacent links differ in time by at most one. Left force links have time at most 1, and right force links have time at least b−1. Therefore every potentially nonzero left oscillation has distance at least b−2. Taking the supremum bound in the previous display gives 72Eβ² α^(b−2)/(1−α). Integrate over the two interpolation parameters and the outer endpoint law. R28's signed inequality 1−P≤E_Q ℓ/2 supplies the factor 36. [Endpoint law and interpolation](YM-R28-boundary-covariance.md).

**Kernel-checked.** The declarations `covariance_budget`, `influence_step`, `influence_distance_super`, `influence_covariance`, `influence_strip_covariance`, `influence_cubic_tail` and `influence_purity_seed` check the finite oscillation comparison, constants, limiting decay and logarithmic threshold. The compact Wilson single-link comparison, identification of the force oscillations and the integrated R28 comparison above are paper arguments. [Formal hypotheses](../formal/YMFormal/Influence.lean).

**Reproduced.** Enumerating the free-link dependency graph on transverse side four gives left-to-right distances 0, 1 and 2 for b=2,3,4 and maximum row multiplicities 16,18,18. For the physical rectangle shape the exact rational scan gives the following first sufficient b under the checker’s conservative rational deficit threshold 1/46. The preceding width misses that threshold in each case. [Exact checker](../ledger/evidence/YM-R32/influence.py) · [Results](../ledger/evidence/YM-R32/controls.txt).

| Bare β | 1/100 | 1/40 | 1/25 | 1/20 | 11/200 |
|---|---:|---:|---:|---:|---:|
| First sufficient half-width b | 8 | 21 | 63 | 244 | 3,587 |

These widths test a deterministic upper estimate of the full trace. They do not locate the physical correlation length.
