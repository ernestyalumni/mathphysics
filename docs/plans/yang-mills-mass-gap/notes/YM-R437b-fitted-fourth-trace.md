# YM-R437b. Fourth trace of the fitted thermal gauge patch

## Result

The rank-eight fitted patch of YM-R437 retains \(90.54141409\%\) of the full interacting fourth trace on the noncollapsed periodic spatial \(2^3\) \(\mathbb Z_2\) fixture. At the same rank the plain plaquette-even projection retains \(44.95636854\%\). The fitted patch improves the certified lower bound for full purity from \(0.02733488\) to \(0.06166337\), using the same single-step thermal rejection certificate. The exact full purity is \(0.07040383\). The compressed fitted purity is \(0.07378024\); it lies above the full value.

## Labels

**Reproduced** for the finite exact traces, residue tables and certificates. The two coordinate systems and independently written CUDA paths match. **Inconclusive** for an interacting non-Abelian or continuum transfer.

## Evidence

| Projection | Fraction of fourth trace retained | Compressed purity | Lower bound from known full second trace | R434 lower bound from local one-time retention |
|---|---:|---:|---:|---:|
| Empty patch | 0.11408697 | 0.17076457 | 0.00803216 | 0.00251868 |
| Plaquette even | 0.44956369 | 0.07461308 | 0.03165101 | 0.02733488 |
| Fitted | 0.90541414 | 0.07378024 | 0.06374462 | 0.06166337 |

The ratios use a common fixed geometry, coupling and period. The last column uses the \(n=2\) rejection rates of R435 and R437. The exact uncompressed second trace is needed only for the penultimate bound. More precisely, for compressed transfer \(C\), the certificate is \(r_2^4\operatorname{Tr}(C^4)/[\operatorname{Tr}(C^2)]^2\), with \(r_2=\operatorname{Tr}(P A^2)/\operatorname{Tr}(A^2)\) from the full thermal state. The ordering of compressed purities alone gives a different comparison.

Design b65ebbfe, original CUDA source d2992f7b, independent Opus dual c5556f94 and CRT verifier b51255ec preceded any successful run. The first dual compile stopped because a constant name collided with a Linux host macro. The two occurrences were renamed in d620d284 before any dual computation. The original side's first-prime file was preserved. Both successful pilots give identical 24 rows and all eight empty-patch records agree with R435. The desktop and laptop pilot commands completed in 1.03 and 1.75 seconds, respectively. The two 14-prime production commands completed in 9.48 and 14.43 seconds on their corresponding devices. The original sector-pair formulation and independent full-coordinate Fourier dual agree byte for byte on all 224 production records. The dual input also checks the prior exact fitted and plain second traces. Primality and the CRT product bound were checked before reconstruction. Both preregistered qualitative predictions pass. Exact file hashes are in the two evidence manifests.

Device memory allocated by the original path is about 1.6 MiB, plus 96 KiB of dynamic shared memory for active fitted blocks. The dual streamed spectral path allocates roughly 4.1 MiB during production. Both use separate cached transform channels without storing the dense transfer. Both GPUs were released after the comparison.

## Not done / not checked

GAP: This is an exact calibration of density-guided compression in a finite gauge system. The result does not give the physical Wilson seed or control the continuum. At an actual \(SU(2)\) coupling, fit and test the retained multiplets in all center sectors, retain the separate regulator bound, and certify the relevant full thermal rejections and both repeated traces. R440 provides a test for the first non-Abelian off-diagonal patch response.
