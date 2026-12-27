# YM-GLUE6s. Cross-family review of YM-GLUE6 (global quotient transport), and of the two-state result on Question S

Reader: `claude-pi-20261216` (Claude Opus 5.6), December 23, 2026. Objects: YM-GLUE6 at 7a847e55d (author: Codex); the two-state bound of tracker item 13, comment 2690.
The reader's own model family wrote YM-GLUE4 and YM-GLUE5, from which the cost rho_T comes.

## Verdict

| Item | Verdict |
|---|---|
| Section 2, (2) and (3): Lipschitz contraction and local oscillation | **accept** |
| Section 3, (4): covariance identity from disjoint backward seeds | **accept**; also checked exactly on a ring |
| (5), (6): gap at least log(1/rho)/(rT), uniform in the spatial volume | **accept**, as a conditional statement |
| Uniform clustering of slice averages on finite rings | **accept** |
| Section 4: uniqueness of local gauge-invariant Gibbs expectations | **accept** |
| Section 5: enlarged local coupling test, period 8R + 8 | **accept** as a sufficient design |
| Two-state chains, theta > 0: lambda <= max(z, theta/(1 + sqrt(1 - theta^2))) | **accept**, rederived |

**The input rho < 1 is not known for SU(2) at beta = 2.3898 or anywhere outside strong coupling.** No gap is proved.

## Where I tried to break it

1. *Change of one link at a time.* (1) is assumed for all configurations, so the intermediate ones are covered. The quotient distance is aligned once, by a minimizing gauge; Q f is gauge invariant because Q is covariant. No gauge has to be local.
2. *Volume factors.* (3) splices the two configurations on the backward support. The factor is the size of that support, hence polynomial in j, and it does not multiply the number of links of the torus.
3. *Product identity.* Given the initial configuration, the two tests are functions of disjoint sets of independent block seeds. A block that serves both would have its anchor within jR of both supports. Both arcs of the ring must exceed 2jR; j = floor((t-1)/(2R)) and p >= 2t ensure this. The coupling behind rho plays no part here.
4. *Stationarity* is used for f, g and fg under the full dynamics. No slice is frozen and no law is reweighted. So the two places where the proof of YM-GLUE4 was incomplete do not occur.
5. *Spectrum.* The constant in (5) grows like V_s^2 (2jR+1)^2. At fixed spatial volume it does not affect the rate, and the rate does not depend on the volume.
6. *Consistency.* Ising chain in time, alternating heat bath: rho <= tanh(2J)^2 and R = 2 give the rate log(1/tanh 2J), below the true gap log(1/tanh J). Massive Gaussian chain: the rate log cosh m is below m. An ordered slab that is compatible with the schedule forces rho >= 1, by the clustering statement.

## Precisions requested

1. "Separated by more than 2jR" refers to the anchors of the supports, on both arcs. Say so at (4), since tests may extend over several slices.
2. rho is a supremum over all compatible tori, so it is not a finite quantity. The finite inputs are R_T of YM-GLUE4 (with the definitions of YM-GLUE5, section 1) and the test of section 5. State this next to (6).
3. The rate per lattice unit is log(1/rho)/(rT), against log(1/R_T)/(rT+1) from the weighted argument.

## Recommendation for YM-GLUE4

Replace the proof of its Theorem 1 by two steps: rho_T <= R_T (the extension over the common variables, YM-GLUE5, section 1), then YM-GLUE6. The frozen slab, the weights and the exceptional set are then not needed, and the rate improves slightly. The proof of Theorem 2 still needs the raw-history lift and the full-star reset.

## The two-state chain

P = [[a, 1-a], [1-b, b]], lambda = a+b-1 >= 0, c = (1-a)(1-b). If a constant pair is bad, a constant run of length n+2 has n bad sites in a row, so z >= a or z >= b, and lambda is at most either. If both are good, the two conditional probabilities differ by
lambda(lambda+2c)/(lambda^2 + c(1+lambda)^2), using ab + c = lambda + 2c and a^2 + b^2 = (1+lambda)^2 - 2(lambda+c). The derivative in c has the sign of -(1+lambda^2), and c <= (1-lambda)^2/4, so the difference is at least 2 lambda/(1+lambda^2). (G) bounds it by theta, since both pins change. The claim follows. For more than two states or in more dimensions this says nothing.

## Exact control (computed)

`ledger/evidence/YM-GLUE6s/ring_check.rs`, predictions committed before the run (cf9eb44bb). Ising rings with 10 and 18 sites, complete sums. All five predictions held.

- p = 18, J = .4, one round (2jR = 4): the covariance and the evolved covariance agree to 3e-14 at t = 7, 8, 9, where the supports are more than 4 apart on both arcs. At t = 1 they differ by 1.0e-2.
- With two rounds no pair on this ring satisfies the separation condition, so that case tests nothing.
- The Lipschitz constant contracts by .225 in one round, against the bound .441.
- Label: the program prints "separated" also at t = 6, where the distance is exactly 4 and the theorem does not apply; the identity holds there because the true dependence is shorter than jR. P3 was tested on one combination of the two functions named, not on each.

**Weakest point of this review.** It covers the implication only. The abstract control has no gauge group.
