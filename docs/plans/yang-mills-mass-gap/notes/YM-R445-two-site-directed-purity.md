# YM-R445. Directed all-spin purity on the interacting two-site SU(2) control

## Result

Two independently authored rational reducers agree on every one of the 48 registered interval and decision records. The collapsed spatial \((1,1,2)\) box retains all six indexed magnetic faces and the full electric spin tail. The period comparison is \(Z_4/Z_2^2\). At the largest registered spatial coupling \(s=0.01\), the results are

| Temporal \(t\) | Full purity interval | \(1/45\) | \(1/80\) |
|---:|---:|:---|:---|
| 0.15 | [0.988168887269, 0.989381632948] | passes | passes |
| 0.18 | [0.983282992576, 0.984492267389] | passes | excludes |
| 0.24 | [0.970984092398, 0.972187526016] | excludes | excludes |
| 2.3898 | [0.111146752111, 0.119236958127] | excludes | excludes |

The categories at this last s also hold at 0, 0.002 and 0.005. All twelve prespecified predictions passed. The numerical thresholds are those of the comparison, applied here to a collapsed anisotropic fixture. R420 retains ownership of the broader two-site contraction.

## Evidence

Design cc1bbf75 and schema ba5c8784 precede the primary reducer 9dad45ab and independently authored Opus reader 838d57f1. Both consumed the 4,379 exact R441 records at eb728e9f after freeze. The outputs agree in each field, with tabs in the primary stream and spaces in the independent stream. All 4,371 upper-triangle input entries across eight sectors, the retained rank calculation and the exact grouped omitted-variance coefficients were checked. The variance coefficients by degree zero through six are \(31/24,21/4,8375/648,3733/162,28601/648,5063/81,1453/36\). Both readers checked the zero-spatial trace against an independent full electric expression, a leakage fixture, and that the retained block alone gives a discrepant purity. For example, at \(t=0.15,s=0\) the retained interval starts at 0.988837752536 while the full interval ends at 0.988830816856.

The primary desktop CPU ran in 1.25 seconds at 18,680 KiB. The independent laptop CPU ran in 1.99 seconds at 20,332 KiB. Both exited successfully and the allocations were released. The separately attempted Grok dispatch did not supply a usable independent reader for this run.

## Scope

**Reproduced** for the directed numerical endpoints and controls. The analytic assumptions and physical identification are given explicitly in the design. The bounds provide a magnetic, full-spin calibration for the local tensor calculations. The growing spatial and isotropic Wilson boxes, the weak-coupling seed and the continuum limit remain open.
