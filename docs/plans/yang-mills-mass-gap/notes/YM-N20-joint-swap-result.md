# YM-N20. Joint winding and neutral swap measurement at the crossover

**Inconclusive at both thresholds.** On the periodic \(6\times12^3\) Wilson box at \(\beta=2.3898\), the joint weight had a mean of \(0.955680639926\). Its registered interval had half-width \(0.013490997413\), above the required maximum of \(0.006\). The precision gate therefore gives **INCONCLUSIVE_GATES** for both the primary \(1/45\) and the descriptive \(1/80\) seed tests. Only the \(n=6\) cell has a completed acquisition.

The design was registered at `7918a94f`. The four stage manifests in `ledger/evidence/YM-N20` identify all 80 compressed streams, including 32 held-out chains sealed at `89a0a9ad`. The training grid selected clipped winding coordinates with \(a=3/2\) for both scores, and \(b=1/8\) for the joint neutral term. The native pilot gave block size 32. Each of the 16 held-out pairs supplied 1,024 draws. The Haar and product controls and all five hot/cold comparisons passed.

| Held-out observable | Mean | Registered interval |
|---|---:|---:|
| Joint winding and neutral weight | 0.955680639926 | [0.942189642513, 0.969171637339] |
| Winding-only comparator | 0.95776 | [0.94523, 0.97029] |
| Joint minus winding, paired | −0.00208 | [−0.00419, 0.00003] |

The independent raw-stream reduction was frozen at `e9d8bf9d`. The comparison at `9a93974a` records agreement on all three intervals and the gate decisions. The producer used the largest of the pair and block errors within each start group. The reviewer used the pair-mean errors for that comparison. The resulting joint hot/cold limits were 0.02859 and 0.02790 against an observed difference of 0.00121. The public record for the complete independent calculation is `ledger/evidence/YM-N20r/reduction-n6.txt` at `9a93974a`.

**Correction to item 7 of the independent review.** The distance from the joint upper endpoint to the primary line is \(e^{-1/45}-0.969171637339=0.008851235146\) to twelve decimal places, approximately 2.49 production standard errors. Item 7 gives \(0.0025\) for that distance. The precision decision uses the interval half-width and stands. This finite sample leaves the physical seed and the continuum gap open.
