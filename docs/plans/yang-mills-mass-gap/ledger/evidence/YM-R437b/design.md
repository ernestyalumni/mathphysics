# YM-R437b. Registered repeated fourth-period trace with a thermal patch fit

## Frozen input and operator

Use only the already matched interacting \(2^3\) spatial \(\mathbb Z_2\) Wilson control from YM-R435 and the patch projections specified in YM-R437. Read retained pattern vectors for the empty, plaquette-even and fitted projections from the following deterministic definition rather than from numerical eigenvectors. For each pivot-zero four-bit pattern \(p\), in order \(0,2,\ldots,14\), use the fitted tilt
\[
                  (h_p)=(15,11,11,0,11,0,0,-11).
\]
The vector in the pair \((x,x\oplus w)\) is \(f^{\rm bare}_p=(16+h_p,16-h_p)\); the even vector is \((1,1)\). For the empty projector use \((1,0)\) if \(p=0\) and a zero vector otherwise. This is the same eight-sector input fixed by the matching readers at YM-R437. Use the R435 tensor scale and full reference fourth trace without changing the couplings.

The neutral complement is the set of zero-flux even masks with link zero absent. Use the same property to choose the sector representative. In the compressed sector set \(f_i(x)=f^{\rm bare}_{p,i}\sqrt{d_{x\oplus iw}}\). The square root is integral because this spatial multigraph is bipartite and Eulerian link sets have even cardinality. Put \(n_x=\|f^{\rm bare}_p\|^2\), with \(n_x=1\) for a zero vector, and use \(D=\operatorname{lcm}(512,754,962)=7141888\) for the fitted projector and \(D=1\) or \(2\) for empty or even respectively. The positive compressed transfer \(C\) has entries
\[
 C_{xz}= W_{xz}/\sqrt{n_x n_z},\qquad
 W_{xz}=\sum_{a,b=0}^1 f_a(x)m_{a\oplus b}(x\oplus z)f_b(z).
\]
The fourth trace numerator \(D^4\operatorname{Tr} C^4\) is an integer by cancellation around each closed trace. Positivity and eigenvalue interlacing give \(0\le D^4\operatorname{Tr} C^4\le D^4 2^{305}<2^{397}\), since \(\dim\mathcal H=2^{17}\), \(\|d\|_\infty=2^{24}\), and \(\|M\|=\sum m=4^{24}\). The formula includes the full physical trace over all sectors.

For a streamed position-space implementation define \(e_x=D/n_x\), \(G_{bc}(y)=e_y f_b(y)f_c(y)\), \(z=x\oplus v\) and
\[
 B_v(x)=\sum_{a,b,c,d} f_a(x)f_d(z)
  \sum_y G_{bc}(y)m_{a\oplus b}(x\oplus y)m_{c\oplus d}(x\oplus y\oplus v).
\]
Use the channel symmetries plus modular XOR convolution to evaluate the inner sums. The exact scaled contribution at difference \(v\) is
\(\sum_x e_x e_{x\oplus v} B_v(x)^2\). A blinded full reference reader should derive an independent dual formulation in the uncompressed neutral coordinate space. A direct CPU evaluation of the inner sums on at least two small differences is an optional third comparison. The two complete reader outputs must precede opening the comparison.

## Records and bounded run

Use this ordered prime list:
\[
998244353,\ 1004535809,\ 469762049,\ 167772161,\ 754974721,\
1224736769,\ 2013265921,\ 1811939329,\ 2113929217,\ 1000000007,\
1000000009,\ 1000000033,\ 1000000087,\ 1000000093 .
\]
Check primality, pairwise distinctness and an adequate product before reconstruction. For the first-prime pilot emit all eight sectors of the empty, even and fitted sums \(\operatorname{Tr}((DC)^4)\). Then emit even and fit over all 14 primes in sector-major order, with projector order even then fit within each sector, and the prime order above. A row is
\[
\texttt{patch4 cube interacting SECTOR PROJECTION PRIME NUMERATOR}.
\]
The pilot has 24 lines, the production run 224 lines. All program diagnostics go to stderr.

First-prime gate: The empty rows recover R435's empty-patch numerators. The two readers agree exactly on all 24 pilot rows. Each pilot must complete within 180 seconds and use at most 1 GiB device memory. If the gate fails, preserve both outputs and stop before production. Otherwise run the two full readers under separately logged claims. Allow 35 minutes per GPU, <1 GiB device memory and <200 MiB scratch. Preserve the first failure.

Compare all 224 residues before CRT. Verify positive exact reconstructed traces and the bound by the full R435 trace in each sector. Check that the independently established second traces can be used with the same scaling, rank, and transfer. Record both \(\operatorname{Tr} C^4/\operatorname{Tr} A^4\) and the compressed purity \(\operatorname{Tr} C^4/(\operatorname{Tr} C^2)^2\). For the full-purity certificate use R434 with the R437 \(n=2\) one-time gain,
\[
    P_{\rm full}\ \ge\
    (\operatorname{Tr}(P A^2)/\operatorname{Tr}A^2)^4\,
    \frac{\operatorname{Tr} C^4}{(\operatorname{Tr} C^2)^2}.
\]
Compare also the stronger bound \(\operatorname{Tr} C^4/(\operatorname{Tr} A^2)^2\) available when the exact full second trace is already known. This is a finite fixture calibration.

## Predictions before fourth-period data

In the interacting cube the fitted fourth trace should retain more mass than the even fourth trace, and each rank-eight projector should retain more than the empty patch. Predict that the fitted projection gives a higher certified lower bound for full purity than the even projection using either registered denominator. A change in compressed purity itself is an observed outcome. Even and fit give the same rank on each patch. Accept the exact result even if a qualitative prediction fails, and report the discrepancy. No claim about a Wilson \(SU(2)\) action or a continuum mass gap follows from this fixture.
