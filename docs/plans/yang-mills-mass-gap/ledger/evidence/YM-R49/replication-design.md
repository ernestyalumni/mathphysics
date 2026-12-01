# Independent long winding-sign replication

**Exploratory statistics.** The four-chain pilot flagged n=2 at β=2.4 and 4, and gave an inconclusive threshold comparison at n=4, β=2.4. Freeze these results. Replicate the borderline cell first, then the moderate-coupling flag, then apply the same observer to the measured-band geometries. No later threshold, time, or observable may be chosen from these new data.

Run the eight cells (n,β)=(4,2.4),(2,2.4),(6,2.27),(8,2.37),(6,2.285),(8,2.385),(4,2.04),(4,2.07), strictly in the listed order. Each has eight independent seeds 105101+10c+r where c and r start at zero, alternating hot and cold starts. Discard 2,048 heat-bath sweeps and record the next 4,096. Use the unchanged opposite-slice observable, one CPU thread at low priority, an individual center-flip test per chain, and the existing fixed end of the machine allocation. Keep completed chains and label incomplete cells. Never pool across β or pilot/replication.

Use the same descriptive decision as the pilot with eight chain means and Student's two-sided 95% factor 2.364624 at seven degrees of freedom. For each completed cell additionally disclose the hot-start and cold-start mean difference, the signed individual-slice mean and the range across all chains. Checkpoint at each chain. No observed result, including agreement between chains, is an equilibrium bound.
