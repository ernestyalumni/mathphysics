# YM-R497a. Replayed conditional Wilson response

Twenty R491 chains with 20,480 total fields were replayed in
their original order. Both Gaussian constants and the synthetic
control passed. All 20,480 baseline values reproduce the sealed
R491 baseline exactly. Independent complex matrix arithmetic
checked 160 selected force, Haar and cutoff records. The largest
absolute discrepancy is \(1.848\cdot10^{-13}\). The same bound
holds for reassembling the selected Stein values with the primary
divergence and the independently calculated density contributions.

| Dimension | \(\beta\) | Baseline mean | Controlled mean | Variance ratio | Half-mean difference before | Half-mean difference after |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 8 | -1.750731 | -1.586732 | 0.204201 | 0.029877 | 0.032178 |
| 2 | 32 | -1.669713 | -1.624680 | 0.029211 | 0.035539 | 0.011183 |
| 4 | 8 | -1.604399 | -1.528058 | 1.734287 | 0.806626 | 0.866159 |
| 4 | 32 | -1.816802 | -1.919892 | 0.291298 | 1.517081 | 0.104005 |
| 4 | 128 | -1.846078 | -1.872466 | 0.064722 | 1.530131 | 0.064873 |

The registered \(\beta=128\) gates of variance ratio at most
\(1/4\) and half-mean difference at most \(0.30\) both pass.
At that cell the variance across block means with block length
128 fell from \(6.458711\) to \(0.395049\). At \(d=4,\beta=8\)
all four block variance comparisons favor the baseline.
The five complete comparisons are in the accompanying report.

These are empirical fluctuation and order diagnostics on
already acquired conditional fields. The exact integration
by parts gives a mean-zero control under the specified
conditional law. The diagnostics give no equilibrium uncertainty
interval, continuum limit, or control of unconditioned Wilson
spectral mass. The independent reader used the primary directions
and divergence and therefore checks the density terms and
composition rather than every polynomial coefficient.
