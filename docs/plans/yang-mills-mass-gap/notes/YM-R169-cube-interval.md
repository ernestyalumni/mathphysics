# YM-R169 | A ten-percent logarithmic test on a finite list of pure cubes

## Result

Use the unnormalized Wilson log partition \(g\), the cubes \(C_n\), strips \(B_n\), and transfer cost \(K_n\) of YM-R168. The parameter \(t\ge0\) is common throughout. Define the finite difference
\[
         R(n)=16g(C_n)-g(C_{2n}).
\]
Let \(b\) be an integer with \(2b\ge10^9\). A sufficient condition for a six-percent seed at size \(100\cdot2^{17}b\) is
\[
 R(u)\le\frac1{10}\quad
 \text{for }u=2^j\big(b+\lfloor i b/128\rfloor\big),\quad
       0\le j<18,\quad 0\le i<128.                                \tag{1}
\]
The input on every positive transverse triple \(Y\) is the common spectrum property of section 1, together with permutation symmetry. For fixed \(Y\) the same bases give all times \(k\ge2\), including the floor, consecutive and longer secant times. Bases may depend on \(Y\). There is no identification of bases between different transverse triples. For the Wilson integral this property follows from wilson_axes in YM-R168 NativePressure.lean by the argument of section 1 below. The final enlargement and converse use the Wilson estimates identified in sections 5–6.

There are 2304 tests. The bound is on a **logarithm**. In particular a ratio of at most \(11/10\) suffices. The same result holds with \(R\le 1/10\) at every integer from \(b\) through \(2^{18}b\). At just one width the direct bound \(K_u\le R(u)\) of YM-R168 would not give a \(1/17\) seed from \(1/10\).

Conversely, a six-percent seed at \(m\ge512\) implies \(R(u)\le1/10\) for all \(u\ge1200m\). Thus (1) and the six-percent test are equivalent as **existence of a fixed multiplier before frequency**, with changes of length allowed. The number of scales, the mesh threshold and the final multiple are conservative. None of the tests is known to hold at a physical length.

## Labels

**conjectured**. Paper proof. A parallel Codex investigation supplied the doubled-slice entropy comparison, the discrete estimates and a bound using infinite-volume excess. Here we use a finite reference cube instead, prove the estimates with its potentially subunit leading level, and give a finite list of sufficient comparisons. The conclusion uses the finite Wilson estimates of YM-R134L and YM-R168. There is no measurement, numerical optimization or formalization of the entropy argument.

## Evidence

### 1. Finite reference and normalization

Only two properties are used until the final propagation. The log partition \(g\) is permutation symmetric, and along any one axis its exponential is a sum of powers of nonnegative bases with counting multiplicities. For the Wilson measure one can use the compact positive transfer, as in YM-R165 section 4. Alternatively the separate MomentLimit assumption in YM-R134L is sufficient here. Sort the approximating bases in decreasing order and pad with zeros. The bounded first moment gives the \(i\)-th base at most \(C/i\) for \(i\ge1\). Along a diagonal subsequence obtain limiting bases. The summable majorants for every integer power at least two show that these powers sum exactly to the required partition. All spectral uses below have times at least two. The possible failure at time one is irrelevant. Pressure monotonicity in every side is YM-R168 section 2.

Set \(U=2^{18}b\) and
\[
   A(x)=g(x)-V(x)p(C_U),\quad D(k)=A(C_k),\quad E(n)=A(B_n),
             \qquad d=7/1000 .
\]
These letters have a **finite reference** in this note. For \(1\le x_i\le U\), increase each side successively to \(U\). YM-R168 Pressure.lean, rect_anti, gives \(p(C_U)\le p(x)\), hence \(A(x)=V(x)[p(x)-p(C_U)]\ge0\), also for unequal periods. If instead all sides are at least \(U\), the same argument gives \(A(x)\le0\). Under a side increase by a factor \(r\ge1\), the new \(A\) is at most \(r\) times its previous value by pressure monotonicity. This inequality uses no sign of either excess. It holds even beyond the reference size. As before, \(K_n=2E(n)-D(2n)\).

For a sample \(u\) in (1), use \(D(u)=[R(u)+D(2u)]/16\) repeatedly until the side is at least \(U\), where \(D\le0\). All smaller sides used in that sum are in (1) at the same \(i\). Thus \(D(u)\le 1/150\). Successive samples through \(U\) have ratios at most \(1+1/128+1/b<1.01\). The last comparison in each octave uses \(2b/(b+\lfloor127b/128\rfloor)\le 2b/(255b/128-1)<1.01\). For every integer \(b\le k\le U\) take the preceding sample or \(k\) itself when sampled. It follows that
\[
          0\le D(k)\le(1.01)^4/150< d.                              \tag{2}
\]
At \(U\) use \(D(U)=0\). In fact, the remainder of the forward proof needs only \(0\le D(k)\le d\) on this interval.

### 2. Two time slices of one spectrum

Put \(N=2b\), \(m_*=2^{14}N\), so \(U=8m_*\). Suppose to the contrary that
\[
         K_n\ge s=1/17 \qquad (N\le n\le 4m_*).
\]
On this interval
\[
  0\le E(n)\le8d,\quad s\le K_n\le16d,\quad
  J(n):=E(n)+\tfrac12 D(2n)=K_n/2+D(2n)\le 8.5d.                   \tag{3}
\]
Fix \(n\) and the three transverse lengths \(T=2n\). Multiply each transfer base by \(\exp[-T^3p(C_U)]\), writing the new positive levels as \(\lambda_0\ge\lambda_1\ge\cdots>0\) and omitting zero levels. Then \(e^{A(k,T,T,T)}=\sum_i\lambda_i^k\). Put
\[
 \pi_i=\lambda_i^n/e^{E(n)},\quad \sigma_i=\lambda_i^{2n}/e^{D(2n)},\quad
 v_i=(\lambda_i/\lambda_0)^n,\quad S=\sum_{i>0}v_i,\quad Q=\sum_{i>0}v_i^2 .
\]
The entropy of a distribution is \(H(p)=-\sum p_i\log p_i\). We will use both \(\pi\) and its normalized square \(\sigma\).

The familiar identity \(K_n=2\log(1+S)-\log(1+Q)\) and \(Q\le S\) give \(S\le e^{16d}-1<1\). Since \(Q\le S^2\) one has \(K_n\ge k(S)\) with \(k(u)=2\log(1+u)-\log(1+u^2)\), increasing up to one. The bounds \(k(.06)>.112=16d\) and \(e^{s/2}-1>.0298\) give
\[
             a=.0298\le S\le.06,\qquad 0<Q\le S^2 .               \tag{4}
\]
For the first numerical inequality use \(\log(1+x)\ge x-x^2/2\) for the positive terms and \(\log(1+x)\le x\) for the subtracted term. For the second use \(e^x\ge1+x+x^2/2\).

For later Taylor estimates, \(\sum\sqrt{\sigma_i}=e^{K_n/2}<2\). The new top level can be below one. Use
\[
 n\log\lambda_0\ge D(2n)-E(n)\ge-8d
\]
by comparing the two time sums. With \(k=\lfloor n/2\rfloor\ge b\), (2) and monotonicity give \(A(k,T,T,T)\le (T/k)^3d\le4.1^3d\). Consequently
\[
 \sum_i\sqrt{\pi_i}\le\sum_i(\lambda_i/\lambda_0)^k
          \le\exp(4.1^3d+4d)<2.                                   \tag{5}
\]
For either probability \(p\) and every \(w\ge0\), these bounds imply
\[
       \log\sum_i p_i^{1+w}\le-wH(p)+3w^2.                         \tag{6}
\]
Indeed \(\sqrt x\log^2 x\le16/e^2\) on \((0,1]\). Expand \(e^{-z}\le1-z+z^2/2\) for \(z\ge0\), sum and use \(\log y\le y-1\). All entropy sums are finite by (5) and the corresponding bound on \(\sigma\).

### 3. A lower bound for the combined entropy loss

Set
\[
       L=H(\pi)/2-K_n+H(\sigma).
\]
By concavity of log with the weights \(v_i/S\) on excited states,
\(\sum_{i>0}v_i\log v_i\le S\log(Q/S)\). Grouping the excited probabilities of \(\sigma\) together only decreases entropy. Hence
\[
 L\ge -\tfrac32\log(1+S)+\frac{S}{2(1+S)}\log(S/Q)
                      +2\log(1+Q)-\frac{Q\log Q}{1+Q}.
\]
This expression decreases with \(Q\) on (4). Its derivative is
\(-S/[2(1+S)Q]+1/(1+Q)-\log Q/(1+Q)^2\). Use the increase of \(Q(1-\log Q)\) up to one and \(2S(1+S)(1-2\log S)<1\). The latter left side increases on (4) by differentiation, and at the upper endpoint is at most \(.12\cdot1.06\cdot7\). Thus
\[
 L\ge\Phi(S),\qquad
 \Phi(u)=-\tfrac32\log(1+u)+2\log(1+u^2)
            -\left[\frac{u}{2(1+u)}+\frac{2u^2}{1+u^2}\right]\log u .
\]

Here and below terminating decimals denote exact rationals. We give arithmetic details since the sign of the drift is important. The bounds \(8/3<e<2.72\) follow by summing the exponential series through order five and bounding the tail starting at \(1/720\) by a geometric sum of ratio \(1/7\). Thus \(-\log a>3.5\), \(-\log .06<3\) and \(\log20>2.99\), the last by \(e^{2.99}<2.72^3/1.01\). At \(a\) use
\[
 \log(1+a)<.02937,\quad \log(1+a^2)>.000887,\quad
 \frac{a}{2(1+a)}>.01446,\quad\frac{2a^2}{1+a^2}>.00177 .
\]
These follow by the cubic upper and quadratic lower log bounds and multiplication. Therefore \(\Phi(a)>-.044055+.001774+3.5\cdot.01623=.014524>.0145\).
For \(a\le u\le.06\) differentiation gives
\[
 \Phi'(u)=\frac{-\log u}{2(1+u)^2}-\frac2{1+u}
           +\frac{2u}{1+u^2}-\frac{4u\log u}{(1+u^2)^2}.
\]
The tangent at \(1/20\) gives \(-\log u\ge3.99-20u\). Use \((1+x)^{-2}\ge1-2x\) and \(1-x\le(1+x)^{-1}\le1-x+x^2\). Thus
\[
 \Phi'(u)\ge-.005+5.97u-62u^2-33.92u^3+160u^4
         \ge-.005+5.97u-65u^2>.11,
\]
the final quadratic being concave with both endpoints above \(.11\). In particular
\[
       L\ge .0145+.11(S-a),\qquad
       S-a\ge K_n/2-s/2\ge J(n)-J_*,\quad J_*=s/2+d .             \tag{7}
\]
When \(J(n)<J_*\), \(S-a\ge0\) still holds by (4). For the middle inequality use \(S\ge e^{K_n/2}-1\) and the lower derivative bound one for the exponential on the nonnegative half-line.

### 4. The discrete change in the three spatial periods

For \(N\le n<4m_*\) put \(\delta=1/n,\ r=1+\delta\). First increase time from \(n\) to \(n+1\) in \(E\) with the spatial lengths unchanged. Then enlarge the three spatial periods from \(T\) to \(rT=T+2\). The exact time change and the three monotone pressure comparisons give
\[
 E(n+1)\le r^4 E(n)+r^3\log\sum_i\pi_i^{1+\delta}
             \le r^4 E(n)-\delta H(\pi)+4\delta^2 .                \tag{8}
\]
Here \(r^3\le1.05\) since \(n\ge64\).

To control the change in \(D(T)\) we need the entropy loss on **four** axes. The spectra after earlier axis changes need not be close in a prescribed norm. Instead take a longer secant and compare its ends with the original cube. Set \(\varepsilon=\lceil\sqrt n\rceil/n\). Thus \((1+\varepsilon)T\) is integral and
\(\sqrt\delta\le\varepsilon\le1.125\sqrt\delta\le.141\).
At step \(k=0,1,2,3\) let \(Y\) consist of \(k\) periods \(rT\) and \(3-k\) periods \(T\). Convexity of the one-axis log power sum, unchanged by the linear pressure subtraction, gives
\[
 A(rT,Y)-rA(T,Y)\le
   \frac{\delta}{\varepsilon}
       [A((1+\varepsilon)T,Y)-(1+\varepsilon)A(T,Y)].             \tag{9}
\]
The mixed transverse lengths \(Y\) enter (9) only by convexity at fixed \(Y\). For the first term in brackets use the upper bound \(r^k A((1+\varepsilon)T,T,T,T)\). This uses pressure monotonicity even when \((1+\varepsilon)T>U\).

For the subtracted term we need a **lower** bound. Each earlier change had some transverse lengths \(X\) between \(T\) and \(rT\). The earlier secant starting at \(T/2\) gives
\[
 A(rT,X)\ge A(T,X)+2\delta[A(T,X)-A(T/2,X)]
              \ge r A(T,X)-.126\delta.
\]
Indeed every side of \((T,X)\) is at most \(rT=2(n+1)\le8m_*=U\). The longer secant endpoint is absent from this lower estimate. Thus \(A(T,X)\ge0\) and \(A(T/2,X)\le(2r)^3d<.063\) by (2). Iterate for at most three changes to obtain \(A(T,Y)\ge r^kD(T)-.4\delta\). After substitution in (9) the spectral term remaining is
\[
 \frac{\delta r^k}{\varepsilon}
  [A((1+\varepsilon)T,T,T,T)-(1+\varepsilon)D(T)]
   =\frac{\delta r^k}{\varepsilon}\log\sum_i\sigma_i^{1+\varepsilon}.
\]
This is back on the original transverse triple \((T,T,T)\). Both (6) here and the \(\pi\) estimate in (8) use just that triple. Thus (6) with \(\sigma\) bounds the right side of (9) by
\[
 -r^k\delta H(\sigma)+3r^k\varepsilon\delta
                    +.4(1+\varepsilon)\delta^2/\varepsilon .
\]
Multiply the four successive estimates by \(r^{3-k}\) to telescope. The error coefficient in units of \(\delta^{3/2}\) is at most
\(12\cdot1.05\cdot1.125+1.6\cdot1.05\cdot1.141<17\).
We obtain
\[
          D(T+2)\le r^4D(T)-4\delta H(\sigma)+17\delta^{3/2}.       \tag{10}
\]
Combining (8) with half of (10), using \(r^4-1-4\delta\le7\delta^2\) and \(J\le.0595\), yields
\[
 J(n+1)-J(n)\le \delta[4D(2n)-2L]+10\delta^{3/2}.                   \tag{11}
\]
The sign follows from \(4J=2K_n+4D(2n)\). The proof did not differentiate a function of four continuously varying lattice lengths.

### 5. A finite contradiction

By (2), (7) and (11), the bracket is at most
\[
       -.001-.22(J(n)-J_*).
\]
Set \(Y_n=J(n)-J_*+1/220\). Then \(Y_{n+1}\le(1-.22/n)Y_n+10n^{-3/2}\), and \(Y_N\le.0595-J_*+1/220<.028\). Iterate to \(m_*\). The product of the positive multipliers is bounded by \((N/m_*)^{.22}\) by comparing the harmonic sum with the integral. Since \(14\cdot.22>3\),
\[
   Y_{m_*}\le .028/8+20/\sqrt{N-1}<.0035+.00064<1/220.
\]
Thus \(J(m_*)<J_*\). Now use \(D(2n)=J(n)-K_n/2\le J(n)-s/2\) instead of just (2). The bracket in (11) is at most \(4(J(n)-J_*)-.001\). For \(n\ge m_*\), \(10/\sqrt n<.0001\). Consequently \(Z_n=J_*-J(n)+.000225\) satisfies \(Z_{n+1}\ge(1+4/n)Z_n\). The product from \(m_*\) through \(4m_*-1\) is \(\prod_{j=0}^3 (4m_*+j)/(m_*+j)\). Iterating to \(4m_*\) gives
\[
   Z_{4m_*}\ge\left(\frac{4m_*}{m_*+3}\right)^4 Z_{m_*}
                       >81\cdot .000225.
\]
But \(J\ge s/2\) requires \(Z_{4m_*}\le .007225\), a contradiction. Some \(N\le n\le4m_*=2^{17}b\) therefore has \(K_n<1/17\). Apply YM-R168 Uniform.lean, enlarge, to the common output \(100\cdot2^{17}b\). For \(K_n\le1/17,\ t\ge0,\ n\ge512,\ v\ge100n\), the ratio at \(v\) minus one is at most \((425/6796)(1699/1700)^{v/n}\le3/50\) by YM-R134L Realization.lean, wilson_ratio_wide. The real exponent \(v/n\) is at least \(100\). No rounding is needed.

### 6. Converse and frequency

For this paragraph only, revert to \(D_\infty(k)=g(C_k)-k^4p_\infty\) as in YM-R168. If Six holds at \(m\ge512\), every \(v\ge600m\) satisfies
\[
   (1699/100)K_v\le(.99)^{v/m}\le1/400 .
\]
Indeed the exact statement wilson_growth_wide in YM-R134L Realization.lean at lines 120–124 is
\[
 (1699/100)K_v\le ((1699/100)K_m)^{v/m}
 \quad(t\ge0,\ 512\le m\le v,\ K_m\le1/17).
\]
Here \(v/m\) is a real exponent and \(v\) is any such integer. Six gives \(0\le K_m\le99/1699<1/17\) by YM-R168 Uniform.lean, six_cost, and positivity of the transfer cost. Monotonicity in the base and then decrease in the exponent on the base \(.99\) give the asserted upper bound. Uniform.lean, power600, checks the final rational power. The following separate paper calculation converts the cost estimate to a cube bound. At \(u\ge1200m\) let \(v=\lfloor u/2\rfloor\). By \(2v\le u\le2v+1\) and YM-R168 pressure monotonicity,
\(D_\infty(u)\le [u/(2v)]^4D_\infty(2v)\). Use \(R(u)=16D_\infty(u)-D_\infty(2u)\), nonnegative excess and YM-R168 wilson_cube at \(v\) to get
\[
  R(u)\le16D_\infty(u)
       \le16(1+1/1200)^4D_\infty(2v)
       \le16(1+1/1200)^4\cdot15K_v <1/10.
\]
This also treats odd \(u\).

Suppose \(M_i\to\infty\) on any filter. At each index all terms use \(t_i\). A fixed multiplier \(L\ge1\) giving Six at \(L M_i\) frequently thus gives (1) at \(b=1200 L M_i\) frequently. Conversely frequent success of (1) at \(b=L M_i\) implies frequent Six at \(100\cdot2^{17}L M_i\). Both tests include \(t_i\ge0\). The lower cutoffs in the proof hold eventually. The 2304 comparisons in (1) must be simultaneous at the same index. No conclusion follows from having separate frequent sets for each of the comparisons without a common hit.

## Not done / not checked

GAP: a pressure difference of order \(1/n^4\) with an explicit coefficient is still needed on a set of physical cubes. A bound that tends to zero per site without this rate does not provide (1). The constants do not describe feasible simulation sizes. The argument proves no physical input, uniqueness statement or continuum spectral exclusion.

## Resume here

Test the scale interval by a joint comparison of replicated cubes with flat permutation boundary conditions. The estimates above consume only the finite logarithmic differences and do not require an infinite-volume pressure as data.
