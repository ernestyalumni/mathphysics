# NA1rw independent replay comparison

**Computed, exploratory statistics on the sealed finite proxy.** The primary Jacobi reader and the independent Householder/shifted-QR reader agree under the registered comparison at `5d984e155`. The input is the fixed confirmation with 1,775 outer configurations, 64 cube draws per configuration and six features at flow step five.

| Artifact | SHA-256 |
|---|---|
| NA1rv confirmation | 02048a9ead49ee0228db8e9f9a28c654bc9de45c17084c77157ede39b869ac8d |
| Primary NA1rw JSON | 1fdba7cbc02a5ada4a69110ea681cbcb447160a3a53626640b3e34fa0f8fe258 |
| Independent NA1rw JSON | 664625cfe7da95b1a432f13280c5c227956b968570f3bcf7a85fb250055b879c |
| Earlier scalar confirmation JSON | 3e99fbddfd3f60c9b8e300765fc9cc258a64ef6e8fb618395e8f1b18e0e96c80 |

Both matrix JSONs were sealed before comparison. Exact checks covered metadata, keys, dimensions, direction names, flags, nulls and symmetry of all five matrix estimates and their entrywise errors. The recursive comparison covered 1,388 numeric fields including all 36 directions and their deterministic ranges, outer means, signed eigenvalues, whitening and rank diagnostics, ordered eigenvalue jackknife errors, and the relative-gap diagnostic. The maximum difference divided by max(1,|a|,|b|) was 4.719×10⁻¹⁴, on the broad-direction variance standard error, below the registered 10⁻⁹ tolerance. All 108 separate scalar-axis estimates and errors agreed with the prior frozen scalar JSON, maximum scaled difference 5.041×10⁻¹⁴. No discrepancies. Only results files were compared; the fields were acquired previously and the independent matrix reducer ran once.

**Outcome.** The empirical outer covariance has rank six, condition number 33.52, and valid whitening for all 25 deleted blocks. The minimum eigenvalue of the whitened 0.10L−G margin is 0.009842 with jackknife SE 0.013501. Its registered three-SE lower margin is −0.030660, so the six-direction span does not pass that width diagnostic. The lower-energy diagnostic passes at 0.347486 after subtracting three SEs; the signed-gap review flag is false (minimum gap plus three SEs 0.092384). The maximum relative-gap eigenvalue is 0.078228 with SE 0.030011. These exploratory statistics concern the selected six-dimensional span only. They do not establish population matrix order or refute the prior fixed broad-direction result.
