# YM-N12. Four-time Wilson contrast from 128,000 individual slice records

## Result

For the fixed four-plaquette operator trained on the earlier, separate $24^3\times16$ ensembles, the primary four-time contrast at $q=1/2$ has **strictly positive realized sample means in all eight independent $32^3\times16$ streams**, allowing every slice value to vary over its full decimal rounding cell. All four registered between-stream sampling intervals contain zero. The slice data resolve the sign for the measurements taken; two streams per coupling do not resolve the sign of each underlying ensemble expectation with the registered procedure.

## Labels

**Reproduced** for the exact-decimal sample contrasts, the serialization bounds and the independent lag-covariance recomputation. **Inconclusive** for all four primary population signs and for the continuum criterion. This retrospective measurement uses eight earlier simulations and a previously frozen operator. It does not recover the unrounded samples of YM-N11.

## Evidence

The input selection and analysis were frozen at the design commit preceding the scientific read. Each of the eight registered files contained 16,000 complete configurations, all four ordered smearing levels and sixteen time slices. None had a partial trailing measurement. The weight vector, all seeds, temperature, primaries and secondaries are specified in the task packet. The reader of the original slice values is modeled on the full `.12e` writer in the existing torelon scan. Its largest individual half-last-decimal radius was $5\times10^{-14}$.

For each configuration and periodic time origin put $d_t=Y(t+1)-Y(t)$ for the trained real combination of the four slice observables. The direct test averaged $d_t[d_{t+s+2}-qd_{t+s+1}]$. Expanding and shifting the periodic origin shows that this equals $qC_s-(2q+1)C_{s+1}+(q+2)C_{s+2}-C_{s+3}$. The per-configuration average of $Y$ can be removed from each $Y(t)$ because all four stencil coefficients sum to zero. The product bound for reconstructed differences $x,y$ with absolute input radii $e,f$ is $e|y|+f|x|+ef$. Its terms are summed with the absolute stencil weights. The primary implementation uses integers for the slice values, registered vector, products and error estimates. The independent evaluator reopens each raw stream, centers each operator on each configuration, constructs all four lag covariances in extended precision, and takes the stencil afterwards. Across 32 contrasts its largest difference from the reported exact-integer estimates was $2.24\times10^{-23}$ (upper rounding).

Here the primary numbers are in units of $10^{-12}$. The final column is the outer sampling interval including the deterministic printing allowance.

| $\beta$ | realized mean | printing radius | stream SE | outer interval |
| ---: | ---: | ---: | ---: | --- |
| 2.55 | 9.63079 | 0.00001174 | 2.15915 | [−100.321, 119.582] |
| 2.60 | 1.94431 | 0.00000982 | 0.12571 | [−4.458, 8.347] |
| 2.65 | 3.36056 | 0.00000845 | 0.61693 | [−28.056, 34.777] |
| 2.70 | 2.83252 | 0.00000743 | 0.44015 | [−19.582, 25.247] |

For two independent stream means the sample SE is half their absolute difference. The four registered comparisons use the $t_1$ critical value $\cot(0.00625\pi)$, conditional on comparable stream-mean variances and approximate Gaussianity. A serialization allowance $r$ on the reported equal-weight mean, obtained from both stream radii, can also move this SE by at most $r$. Thus the outer interval adds $(1+t_*)r$ to each side of the printed-data interval. Half-stream primary signs agree throughout three couplings; one half is negative at $\beta=2.60$. At the fixed secondary $q=3/4$ all four-coupling sample means are positive, and only the $\beta=2.60$ interval excludes zero. The individual fixed-operator and $s=2$ sensitivity results, including sign disagreements, are in the full readout.

From the evidence directory, `RAW` is the directory with the eight original slice files specified in the task packet:

~~~sh
python3 slice_filter.py "$RAW" > "$OUT/integer.txt"
diff integer.txt "$OUT/integer.txt"
OPENBLAS_NUM_THREADS=1 python3 slice_replay.py "$RAW" "$OUT/integer.txt"
~~~

The report stores SHA-256 for every source and every primary/secondary mean and half-stream value. The serialization estimate concerns the output writer. Prior finite-precision errors of the simulation and detailed-balance or equilibration errors are separate.

## Not done / not checked

No lower bound on the Wilson Hamiltonian follows from testing a single operator and a finite thermal period at fixed bare couplings. The positive realized signs do not supply the universal four-time inequality on future words of the selected continuum theory. To reduce sampling uncertainty in these specific primary comparisons, genuinely independent streams would be needed under the chosen analysis.
