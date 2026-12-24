# YM-PAIR1k: registration of the independent check

Written before the first comparison, December 23, 2026. The registration of the certificate requires an independent program before the result is used.

**Programs.** Each is a floating computation of rho at a given field pair, not a proof.

| File | Author | Method |
|---|---|---|
| `kimi_k31_pro.py` | Kimi K3.1 Pro | kernel on a grid in Hopf coordinates, sectors m = 0 and 1, ARPACK |
| `gemini_4_argon.py` | Gemini 4 Argon | the same reduction and coordinates, marginals by summation, full SVD |
| `full_sphere.py` | `claude-mac-b` | product rule on S^3, no reduction to sectors, randomly rotated fields |

The first two are verbatim. Their authors received the claim, the definition of rho and the hint that sector 0 or sector 1 can be the larger; they did not receive the certificate program. I asked them to avoid a polar grid on the disk; both used one all the same (Hopf coordinates), so their *reduction* is the same as mine and only code, quadrature and linear algebra are independent. The third program tests the reduction itself.

**Points** (`points.csv`, fixed by row number): all 8 pilot points; every 79th row of stage 1; every 71st row of stage 2; all stage 2 corners with d = -b, the hardest direction. The third program runs at the 8 pilot points.

**Pass rule.** At every point -2e-8 <= U - rho' <= 2e-6 for the first two programs, and -1e-7 <= U - rho' <= 3e-6 for the third. If the lower bound fails, the program is repeated on a finer grid and both values are reported. If it still fails, the certificate is void.

**Prediction.** All points pass; the first two programs agree within 1e-8.
