# YM-R261r | Independent checks for the open three-center construction

## Result

The conditional Poincaré estimates and the joint inverse moments through every fixed p below 16/5 survive. The constant on the small-price region is non-effective.

## Labels

**conjectured**. Paper audit. Opus 5.5 and Kimi K3.1 Pro read dbc46e76. The checks here include the changes at a71a1c85 and d983748e. No measurement or formal replay.

## Evidence

Use the exact packing of YM-R256 Section 8 with \(J=3\), \(m\) even at least eight, \(t\ge100\) and \((\log t)/m\le D_0\). For \(E\le2\), diagonal Hessian multipliers at a maximizer are at least four and the mixed block has norm at most \(\sqrt{12}\). The simplex estimate in (5) is at most \(18/5+2+1/3=89/15\). Strictness forces first the central discrepancies to vanish and then the remaining discrepancies. Other critical points have a positive partial Laplacian. On the uniform concavity ball the Jacobian can move the mode by \(O(1/t)\), as Kimi pointed out. This is small enough for the radius \(t^{-1/2}\) integral used in the local variance estimate. Compactness is over a finite union of bounded-size families.

In the end removal with \(d\le12/5\), all five radii are at least \(8/5\). Kimi suggested a polynomial comparison for the marginal density. Section 3 actually gives a bounded comparison after normalization here, because all five \(j\) factors carry the same power of \(1+t\), with bounded positive residual factors. The polynomial comparison remains appropriate for the more general removal in Section 4. For \(\lambda<0\) in Section 5 the exact step is \(|\lambda|\ge a\cdot v\ge97/150\), giving positive Laplacian margin \(63/200\). Both points now appear explicitly.

Deletion compares the remaining price in the interval \([E-d,E-d+L_l(d)]\). The two controls \(L_5\le0.31\) and \(L_5-d\le0.12\) follow separately from (14) and the endpoint values. A former shared spin has at most five exterior contributions after one is fixed. Two removals leave rate at most \(0.62\) plus the one-star rate at price at most \(E+0.24\). When that price exceeds \(81/20\), \(E>3.81\) and the left side at the threshold is \(1.12625<1.190625\). For two surviving centers at \(S=24/5\) the comparison costs \(75/202+217/256+63/400<3/2\). With three heavy centers, \(131/64-150/449-434/256\) is positive but just below \(0.0175\). With a light middle, deletion breaks the two remaining ends apart and their rates take a maximum, with margin \(1/40\) at \(d=7/4\). Keeping the oscillation comparison once, rather than once per surviving star, matters here.

For joint moments choose \(5p/16<\gamma<1\). The \(k\) distinct bad blocks have disjoint assigned faces, at most \(96k\) in union, and the sum of their prices exceeds \(2k\). The pointwise bound by their actual full-field prices allows a single application of YM-R174 (4) before marginalization. This gives decay \(\exp[-2k(\gamma-5p/16)t]\) against a fixed polynomial per block. For repeated incidence with multiplicity \(s\), the Hölder regrouping needs \(ps<16/5\). No independence of neighborhoods is asserted.

The cap rate \(4+(18/7)(1-2/\pi)\) times \(11/(3\pi^2)\) is below two. Thus the imported minimum entropy time of order \(M^2/(\log M)^3\) eventually dominates even the cap times fixed polynomials. With the stated oscillation and forest hypotheses this verifies the time comparison. This last use remains conditional on YM-R238, YM-R252 and YM-R256 as does the mixed gradient application on YM-R241 (9).

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R261 | Kimi K3.1 Pro | 2cd70f7808a2b0b6f4bcf679e570c89edb83e2d484ca7668c9ee92fdd273da75 | 83f55693880e8d5fe1fcd440a99aa5df93ed3a7b1a0845a29087b3b8d301fba7 |
| R261 | Opus 5.5 | 2cd70f7808a2b0b6f4bcf679e570c89edb83e2d484ca7668c9ee92fdd273da75 | eda21cb2d6af9a9a3599524a4ea4aef349a82e761512ada1219d1cd3f07ac0ba |

## Not done / not checked

GAP: No endpoint moment, uniformity for growing chains, absolute exterior entropy estimate or physical gap is established.

## Resume here

If the packing changes, recheck unique assigned faces, the four endpoint inequalities and the number of shared spins before using the time test.
