# YM-R90. How much area the shorter-period seed certificate needs

## Result

For the exactly soluble two-dimensional periodic SU(2) heat theory, the physical cost falls through $1/45$ at $t$ between 2.99274749 and 2.99274750 (YM-R85). A test using only partition functions at one eighth, one quarter, three eighths and one half of the target period first certifies that seed between **4.57244173 and 4.57244174** when optimized over the degree-one trial family of YM-R84. If the vacuum weight at the half period were known exactly, the subsequent excited-trace and cost bounds would first suffice between **3.02631696 and 3.02631697**. This separates the loss in estimating the vacuum from the loss in propagating a trace bound. It does not quantify either loss in four dimensions.

At $t=5$ a fixed rational trial root $c=1/4$ works even when each of the three dimensionless inputs has absolute error $0.00163$, in any combination of signs.

## Labels

- **Reproduced.** Arb enclosed the endpoint signs, the derivative signs over 113 interval cells, and the error margin. A second computation using a generalized eigenvalue problem returned the same threshold to the stated precision.
- **Conjectured** under the program's proof labels. The global optimality argument, the infinite-sum tail bound and the relation to the finite-period certificate are given below as paper derivations.

## Evidence

Let $E_d=(d^2-1)/2$ for $d=1,2,\ldots$ and $Z(t)=\sum_d e^{-tE_d}$. The target period has dimensionless area $t$, the half period has area $t/2$, and the vacuum energy is zero. Use the period choices $n=4b$ and $m=8b$ of YM-R84. Set
$$
s_k=\frac{Z((4-k)t/8)}{Z(t/2)^{1-k/4}}\quad (k=1,2,3),\qquad
u_*=\exp(1/90)-1,\qquad \kappa=(1+\sqrt{u_*})^{-1/4}.
$$
Writing $y_d=e^{-tE_d/8}/Z(t/2)^{1/4}$ gives $\sum y_d^4=1$. For a real $c\ge0$ the witness is
$$
F(c)=\sum_d y_d(y_d-\kappa)(y_d-c)^2
=A c^2+2B c+C,
\qquad A=s_2-\kappa s_3,\quad B=\kappa s_2-s_1,\quad C=1-\kappa s_1.
$$
Strict positivity forces $y_1>\kappa$. The normalized excited half-period trace is then $u_n=y_1^{-4}-1<\sqrt{u_*}$. The target trace satisfies $u_m\le u_n^2$, and $H_m\le2\log(1+u_m)<1/45$. For a lower value of $\kappa$ this last chain alone does not guarantee the target. Increasing $\kappa$ only decreases $F$ for each fixed trial. The threshold quoted here is for precisely this guarantee and this family of trials.

The global area check has three pieces. For $0<t\le2$ the largest $y_d$ is $y_1$, an increasing function of $t$, and the calculation gives $y_1(2)<\kappa$. Every trial fails. For $2\le t\le8$, interval arithmetic proves $A<0$, $B>0$, and
$$
\frac{d}{dt}\big(C-B^2/A\big)>0.
$$
The maximizing root $c_*=-B/A$ is positive throughout. At 4.57244173 the maximum lies below $-3.27\,10^{-11}$, and at 4.57244174 it exceeds $5.50\,10^{-11}$. For $t\ge8$, the trial $c=0$ works because $s_1\le Z(3t/8)\le Z(3)$ and the calculated bound gives $\kappa Z(3)<1$. These are global failure and success ranges for the strictly positive test; a scan on isolated lattice points would not establish them. With the vacuum known, the remaining condition instead reads $Z(t/2)-1<\sqrt{u_*}$. Its left-hand side is strictly decreasing. The second bracket in the result encloses its unique crossing.

For the interval calculation, at scaled time $u=kt/8$ let $w_d=e^{-uE_d}$. After the 28th representation, the adjacent-weight ratio is at most $q=\exp[-(2\cdot28+3)u/2]$. In the derivative the adjacent energy ratio is less than two. Thus the omitted contributions to the partition function and its first energy moment are at most $w_{29}/(1-q)$ and $E_{29}w_{29}/(1-2q)$ respectively. The implementation checks that $1-2q>0$ before using either bound. It differentiates the normalized expressions with real balls and subdivides until all required signs are strict. The half-period threshold computation uses the same tail bounds.

For a fixed trial the signed input derivatives are $-(2c+\kappa)$, $c^2+2\kappa c$ and $-\kappa c^2$. At $t=5$, $c=1/4$, the margin is about 0.00341918093. Its ratio to the sum of the absolute coefficients is larger than 0.00163892. This deterministic error allowance applies to simultaneous input enclosures at that point.

A separate eigenvalue calculation uses the two columns $1,y$ with weight $y$. Its largest generalized Ritz eigenvalue crosses $\kappa$ at $4.572441733735$. Terms after representation 119 are omitted in this floating-point cross-check; only the Arb calculation is used to enclose the crossing.

Run from the YM-R90 evidence directory with an external build location:

~~~sh
c++ -O2 -std=c++17 -Wall -Wextra -pedantic optimal.cpp -o "$BUILD/filter-area" -lflint-arb -lflint
"$BUILD/filter-area"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 ritz.py
~~~

The matching results are in area.txt and ritz.txt. An exploratory floating-point test identified the interval from four to five before the certified calculation. Request R-47 was written for the independent reviewer before this exploration.

## Not done / not checked

These thresholds use a two-dimensional heat-character spectrum at one aspect. They give no upper bound on shorter-period costs on the actual four-dimensional tuned Wilson family. An optimal degree-one certificate can fail while the full state already meets the physical seed. The isolated four-dimensional finite-volume applications of YM-R84 use their own estimates.

## Resume here

For the same total simulation time, compare increasing the polynomial degree with directly measuring a longer period. The deterministic input tolerance above gives a baseline for this comparison.
