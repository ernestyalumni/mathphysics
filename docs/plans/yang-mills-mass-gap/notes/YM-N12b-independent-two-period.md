# YM-N12b. A measured sign reversal under time doubling at fixed Wilson coupling

**Measured.** On the periodic $6^3$ Wilson SU(2) spatial lattice at $\beta=2.30$, the same four-time plaquette contrast was negative at time extent 6 and positive at time extent 12. Both signs passed the preregistered joint procedure on 32 independent streams. **Reproduced.** The decimal time-difference and independently centered four-lag reductions agreed to $5.1\times10^{-20}$ or better in the means, halves and variances. **Conjectured** pending independent review for the accompanying exact finite-transfer interpretation. A positive long-period contrast identifies a weighted contribution from sufficiently fast thermal transitions. It gives no lower bound on the vacuum spectrum.

The operator $Y(t)$ averages all spatial plaquette half-traces after four spatial APE steps at $\alpha=0.5$. With $d_t=Y(t+1)-Y(t)$ the primary is the configuration/time-origin average of $d_t(d_{t+4}-0.75d_{t+3})$. All four covariance lags are strictly separated at both periods. Only $T$ changes between populations.

| Period | Streams × retained configurations | Mean | Between-stream SE | Registered one-sided bound | Mean / within-slice-time variance |
|---:|---:|---:|---:|---:|---:|
| 6 | 16 × 1,024 | −2.01073948e−6 | 3.47524522e−7 | upper −1.27000849e−6 | −0.0932884 |
| 12 | 16 × 4,096 | +4.41247146e−7 | 9.02293238e−8 | lower +2.48927891e−7 | +0.0166671 |

The standard errors use equal-weight independent seed means. At $T=6$, 15 of 16 stream means were negative and 13 had both halves negative. At $T=12$, 14 of 16 means were positive and 9 had both halves positive. The two one-sided $t_{15}$ endpoints at 2.13144955 have joint nominal coverage at least 95% under the registered Gaussian independent-stream model. Outward rounding allowances below $2.7\times10^{-15}$ are included. Finite warmup, chain bias, the approximate interval model and finite machine arithmetic remain distinct from decimal serialization.

## Exact interpretation at finite time period

Let $A$ be the positive physical spatial-slice transfer with eigenvalues $\lambda_i$ and $Y$ the bounded multiplication observable. For $C_s=Z^{-1}\operatorname{Tr}(A^{T-s}Y A^s Y)$, define $D_s=C_s-2C_{s+1}+C_{s+2}$. Centering $Y$ yields the same $D_s$. Its terms are $Z^{-1}\lambda_i^{T-s-2}\lambda_j^s(\lambda_i-\lambda_j)^2|Y_{ij}|^2$. The measured contrast is $X=.75D_2-D_3$. At $T=6$,
$$
 D_3-D_2=\tfrac1{2Z}\sum_{ij}\lambda_i\lambda_j(\lambda_i-\lambda_j)^4|Y_{ij}|^2\ge0 .
$$
One has $D_2>0$. For example the spatial configuration with $U_2(v)=\exp(i\pi v_1\sigma_3/3)$ and all other directions trivial has constant 12-face half-trace $1/2$; the other two spatial face types have trace 1. At every smearing step the two opposite staples in each plane sum to a positive scalar times their link or contribute a positive combined update, so $Y=5/6$ at depth four. At the all-identity configuration $Y=1$. Both configurations have neighborhoods with separated values by continuity. The gauge-projected Wilson transfer between spatial configurations has a strictly positive Haar-integral kernel. Thus $(Y(U)-Y(V))A(U,V)$ is nonzero on positive measure, giving $[Y,A]\ne0$. Its kinetic eigenvalues are strictly positive (Wilson character coefficients), and magnetic multiplication is bounded and invertible on the finite box, so $A$ is injective on the physical space. An unequal-eigenvalue pair contributes to $D_2$. Consequently the $T=6$ population sign is strictly negative at this coupling.

At $T=12$ each unordered nonzero-gap pair contributes its positive $D_2$ weight times $g(u)=0.75-\cosh(2u)/\cosh(3u)$ to $X$, with $u=|\log(\lambda_i/\lambda_j)|$. The factor increases from −0.25 to 0.75 and changes sign at $u_*=0.386955659620615\ldots$. Thus the share of $D_2$ from $u>u_*$ is bounded below by $\max(0,X/(.75D_2))$. The separately registered analysis gave $D_2=1.13262380\times10^{-6}\pm6.07937\times10^{-8}$, a plug-in lower fraction 0.51944 and a conservative approximate 95% lower population fraction **0.26294**. These intervals use a separate joint numerator/denominator procedure. The weights include excited-to-excited transitions and depend on this particular operator and time extent. Slower components can coexist with the measured positive contrast.

## Acquisition and reproduction

The primary design is frozen at `8d2529c`. The secondary interpretation is frozen at `c27ff0a`, during acquisition and before viewing any prospective observable. The older $12^3\times16$, $\beta=2.30$, seed 8612 calibration input has SHA-256 `525fd8e7af92a857a2708d377de66bd87c56bc799b3904faee323493b6e1319d`. Two disjoint timing commissions took 7.060 and 10.576 seconds. The conservative forecast was 2,211.5 seconds before a separate 600-second reduction reserve. The 32 production jobs completed in 1,313.8 seconds, substantially ahead of their cutoff. The calibration and timing data are excluded from all quoted results.

The production writer matches the previously archived `torelon_scan` executable SHA-256 `44d537c087c9a320d793b81494b41f79dbd73f701423755247bbde136a9453e7`. Each run used an independent hot start, 3,000 thermalization updates and five updates between samples, with a heat bath and two overrelaxations per update. The writer predates the later correction of the highest possible rounded Philox midpoint. The slice files contain no underlying generator draws with which to audit that event directly. The files contain four smearing levels at every saved configuration; the registered result uses only the 4-step level. All 32 native summaries and 64 raw file hashes passed verification. All primary individual values and half-stream diagnostics are retained in the evidence directory. From there, with `RAW` containing the registered files:

~~~sh
python3 reduce.py "$RAW"
OPENBLAS_NUM_THREADS=1 python3 replay.py "$RAW" exact.txt
OPENBLAS_NUM_THREADS=1 python3 transition_weight.py "$RAW"
~~~

This experiment tests the finite-period sign mechanism. It does not identify a large-period limit, establish an all-word OS inequality, or provide a continuum gap.
