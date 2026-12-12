# YM-R300r | One observed field and the cost of the complementary arc

## Result

Both readings recover (2) and (3), given the single-observation heat comparison in YM-R271. In particular the cost for replacing the arc law cancels with a term in its information. This is a conditional result.

## Labels

**conjectured**. Paper audit. Opus and Kimi separately read YM-R300 at 8a89f54f. The extra steps at fa676c41 were reconciled with their reports. No measurement or formal replay.

## Evidence

1. Against the Markov reference, revealing a connected piece of the path costs its label information plus its field divergence. Subsequent costs are relative entropies of one-step conditionals. The temporal layers cancel between the two field laws once the slices have been specified. The reference cost is \(C_{m-\ell}-\ell g_{m-1}\).
2. The log-likelihood of the Gaussian observation cancels both crossing terms. In the limit dominated by the exterior it can see less than the whole triple, so only an inequality is used. The finite spread of the means provides uniform Gaussian tails. The amended proof records the majorant, compactness of the channels as measures with fixed marginals, and lower semicontinuity of the penalty. At an optimizer a variation of the label conditional on the arc keeps both marginals. The logistic form allows the needed common normalizer. Compactness of the label alphabet here means it is finite.
3. A directed edge can enter the outside charge at just its two endpoint centers. For an inside charge its orientation specifies one center. The adjacent minima on each unimodal parity list sum to the mass minus the peak. The resulting weights obey \(M\ge d^2/12\) and \(P\le7/d\). The density-gradient estimate is for the optimizing ensemble. It is not asserted for every label.
4. Sample the physical label again conditionally on the arc. The physical arc with that label and all the noisy one-center observations keep their joint laws. Gaussian separation for the original physical label gives the lower bound. Restoring the true information and adding the reference cost leaves \(z_m+C_a+C_{m-b}-\ell g_{m-1}\). The term \(C_{m-\ell}\) cancels. The bounds \(z_m+C_a\le I_a\), \(2C_{m-b}\le I_b-z_m\) and \(g_{m-1}\ge0\) give precisely (2). With \(q\ge 2P\) the time is at least \(q^3d^2/(576t(1-q))\), equal to \(d^2/(2304t)\) in this lower estimate for \(q=1/2\).

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R300 | Kimi K3.1 Pro | e54e03bdca56c71761c81d9bc5cfa665fe06d5ef63cf71e811fe31d4329cf9d3 | e16fe98d0597a67863a783f248049a5242ed0e4f2f5fb220fafeb088659d4b89 |
| R300 | Opus 5.5 | e54e03bdca56c71761c81d9bc5cfa665fe06d5ef63cf71e811fe31d4329cf9d3 | c15b51ead44fca85f183e3256602d182cc4f40624c75cd85a5a83a8d540dbc97 |

## Not done / not checked

GAP: The comparison imports the full-field ensemble bound. It gives no estimate on the compressed log return at diffusive times, no thermal seed and no continuum conclusion.

## Resume here

Use the observation at a common spatial slice of the unchanged field. Time translation is sufficient to evaluate each application.
