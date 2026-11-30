# A bounded endpoint statistic for the short-side seed

**Scope.** Finite rectangular Wilson boxes, even short period n, normalized product Haar measure on spatial links. Use the continuous symmetric strictly positive transfer kernel and the trace formula of the mono-notes. The calculations below are a proposed proof on paper pending independent review. The finite involution calculation is **kernel-checked** in `YMFormal.swapDiscrepancy_sum` and `YMFormal.swapDiscrepancy_mem_unit`. The finite fiber inequality is **kernel-checked** in `YMFormal.replica_affinity_le_marginals`. The two-state checks are **reproduced** by exact arithmetic. Uniform control along the weak-coupling sequence is **conjectured**.

## Endpoint exchange

Write A for the kernel of T raised to n/2 and Z for Tr Tⁿ. The two boundary slices x,y at distance n/2 in a periodic Wilson path have density A(x,y)²/Z. Take independent loops with boundary pairs (x,y) and (u,v). On the fourfold product Haar space put a=A(x,y)A(u,v) and b=A(x,v)A(u,y). The swap y ↔ v preserves the base measure and interchanges a and b. The density Q of the endpoints is a²/Z².

Define D=(a−b)²/(a²+b²), which lies between zero and one. Symmetrization gives

    E_Q D = ∫ (a−b)²/(2 Z²) = 1 − ∫ ab/Z² = 1 − exp(−κ).

The middle equality uses ∫a²=∫b²=Z². Integrating the cyclic product ab gives Tr A⁴=Tr T²ⁿ. Thus the seed is exactly E_Q D ≤ 1−exp(−1/80). Positivity makes the denominator nonzero. This calculation includes neutral states and their multiplicities. Computing D requires the integrated half-period kernels.

## A sufficient bound on full paths

Let p be the normalized density of two independent periodic Wilson paths, including internal links. Let S preserve the underlying product Haar measure, be involutive, and induce the endpoint exchange. One example swaps the two spatial configurations on the chosen time slice, leaving the other links in place. The Hellinger affinity ∫√(p·p∘S) can only increase after marginalization to the four boundary fields. This follows by applying Cauchy–Schwarz on each fiber to the square roots of the two conditional densities. The marginalized affinity is exp(−κ). With L=(log p−log(p∘S))/2, the symmetry of sech L and the change of variables by S give

    1 − exp(−κ) ≤ E_p [1 − sech L] ≤ E_p [L²]/2.

For the last inequality integrate (sech x)tanh x ≤ x for x ≥ 0. An upper estimate on the first expectation at the threshold above suffices. A sample mean has exploratory status. Field-dependent choices of S require their own proof of the change of variables.

## A failure of the one-slice exchange

Take the symmetric two-state transfer matrix with diagonal entries 4 and off-diagonal entries 1. Its eigenvalue ratio is r=3/5. For one periodic chain its exact purity is (1+r²ⁿ)/(1+rⁿ)², tending to one. In contrast, exchanging just the middle spins of two unblocked paths gives a limiting full-path affinity of 881/1250. To see this, normalize T by five to obtain the transition matrix P. The stationary probability of a local triple (l,s,t) is P(l,s)P(s,t)/2. The affinity of the two swapped independent triples is

    (1/4) Σ_{s,S} (Σ_l √(P(l,s) P(l,S)))⁴ = (1 + (4/5)⁴)/2.

The rest of each path has already been integrated. At finite n, the triple weight is T(l,s)T(s,t)(Tⁿ⁻²)(t,l)/Tr Tⁿ. The exact check uses this formula for both replicas. At n=16 the two affinities are 0.999436 and 0.704684. For V independent columns, each affinity is the corresponding one-column affinity raised to V. With V=(2n)³, the endpoint affinity tends to one while the one-slice affinity tends to zero. The model already has a positive spectral gap. This excludes an unblocked single-slice exchange as a generally effective certificate, even for a product of gapped systems.

## How much blocking the two-state model needs

Retain the midpoint and the two slices at distance b from it, for 1 ≤ b ≤ n/2. A marked endpoint on the remaining arc can also be retained, because its conditional return weights are common to both paths and integrate linearly. Write d and o for the diagonal and off-diagonal entries of Tᵇ. The probability that the two midpoint spins agree is 1/2, and their exchange then contributes that same amount to the affinity. For each of the two ordered unequal spin pairs, the geometric mean of the two incident weights for one path contributes do, independent of its outer spins. Summing the remaining return weights gives 2·5ⁿ⁻²ᵇ. Since d,o=(5ᵇ±3ᵇ)/2, the exact one-column affinity is

    H_b = 1/2 + 2(2do·5ⁿ⁻²ᵇ / Z)² = [1 + ((1−r²ᵇ)/(1+rⁿ))²]/2.

At b=n/2 this equals the endpoint purity. For V independent columns, the lifted seed test is −V log H_b ≤ 1/80. With δ=1−H_b, its left side lies between Vδ and Vδ/(1−δ). The accompanying script enumerates the exchange explicitly for every b through n=64 in the listed dyadic sizes. It then uses these two rational bounds to classify each b through n=256 in the listed sizes. At fixed r=3/5 and V=(2n)³, the first passing block grows as (log V)/(2|log r|)+O(1). Indeed, with x=r²ᵇ and y=rⁿ≤x, δ=(x+y)(2+y−x)/(2(1+y)²) is bounded above and below by fixed positive multiples of x. A full transverse slice can therefore have a very small overlap even when one column has almost decorrelated.

## A candidate sufficient estimate in a Wilson box

Let W_b(x,y)=Tᵇ(x,y), with the remaining unswapped paths integrated or retained. Suppose the absolute mixed difference of log W_b is at most Δ_b for every four slice states. In the ratio of the two replica weights to the exchanged weights, the four incident bonds contribute two such mixed differences, one for each side of the midpoint. All other factors cancel. Hence |L|≤Δ_b. The path affinity equals E[sech L], so the endpoint cost satisfies κ≤log cosh Δ_b. One sufficient threshold is Δ_b≤arcosh(exp(1/80)). Strict positivity and compactness make Δ_b finite at fixed volume; they leave its magnitude in growing volume open. The bound uses the worst boundary configurations. Estimating a weighted affinity directly could avoid that loss.

For gauge theory the outstanding estimate must cover all transverse degrees of freedom in physical volume, remain uniform in the cutoff, and distinguish the nonabelian target from the program’s Coulomb-phase control. The calculation above establishes none of these estimates for weak-coupling SU(2).

A related sufficient estimate uses the joint law of the two original boundary slices. [The slice information calculation](YM-R13-boundary-information.md) derives κ≤2I(X;Y), exhibits a parity counterexample to single-link tests, and evaluates a free massless-mode control.
