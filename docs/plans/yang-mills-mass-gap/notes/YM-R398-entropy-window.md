# YM-R398 | A variable-step transfer bound from the full-field entropy estimate

## Result

For a four-dimensional ordinary periodic fundamental \(SU(2)\) Wilson box let \(g(N)\) be the log integral in the original probability Haar normalization, with action the sum of \(1-\operatorname{Re}U_p\) and common coupling \(t\). For a transverse triple \(A=(x_1,x_2,x_3)\) let \(p_A\) be the log norm of the positive transfer at those periods, and put
\[
     z_A(h)=g(h,A)-h p_A,\qquad K(h;A)=2g(h,A)-g(2h,A).
\]
These are the log normalized trace and the periodic two-length cost of YM-R370. Use \(L=\log t\) and integer scales
\[
           \sqrt t\le b\le t^{5/8}/L^6,\qquad
                       s=2\lceil3b/4\rceil,\qquad u=2b              \tag{1}
\]
at sufficiently large \(t\).

Under the entropy and transfer inputs below we propose the following simultaneous bounds. First, on the short geometries,
\[
         \boxed{\displaystyle
            z_A(h)\le C L\qquad
                (b\le x_i\le2b,\quad h\ge s).}                      \tag{2}
\]
Next, on arbitrary larger geometries, with no parity or divisibility restrictions in the conclusions,
\[
 \boxed{\begin{aligned}
       0\le z_A(h)\le K(h;A)&\le C L\,\frac{x_1x_2x_3}{b^3}
                                     &&(h,x_i\ge s),\\
          0\le g(N)-p_\infty(t)|N|&\le C L\,\frac{|N|}{b^4}
                                     &&(N_i\ge s).
 \end{aligned}}                                                     \tag{3}
\]
Here \(|N|=\prod_i N_i\), and \(p_\infty(t)\) is the simultaneous limit of \(g(N)/|N|\) at fixed \(t\) as all periods tend to infinity. In particular at \(b=\lfloor t^{5/8}/L^6\rfloor\),
\[
      \frac{K(h;A)}{x_1x_2x_3}\le C L^{19} t^{-15/8},\qquad
              0\le \frac{g(N)}{|N|}-p_\infty(t)
                                            \le C L^{25} t^{-5/2}    \tag{4}
\]
with the corresponding lower bounds on the periods in (3).

## Labels

**conjectured**. Paper deduction from YM-R388 (2), the actual entropy estimate YM-R397 (3) with its stated inputs, and the ordinary positive-transfer and axis symmetries of YM-R370 Section 1. The recurrence argument first proves (2) without an additional hypothesis on the size of any initial trace. The entropy premise includes stationarity and chart inputs on smaller tori. There is no assumption here of a transverse integral expansion or angular determinant comparison at the enlarged scale in (1). No measurement or formal replay.

## Evidence

### 1. A window of actual rings with the same transverse triple

Keep \(A,t\) fixed through this step with all \(x_i\in[b,2b]\) and even terminal period \(s\). For an even period \(m\) in \([b,s]\) use the ensemble quantity \(\Gamma_m(\theta)\) of YM-R388 on that actual ring, with its actual stationary spatial marginal, all original links and round gradients, and the same transverse periods. The required consequence of YM-R397 is
\[
       \Gamma_m(\theta)\le C\big(L+(b/w)^4\big),
                     \qquad 1\le w\le b,\quad
                               \theta\ge C_E w^2/t .                \tag{5}
\]
Enlarge \(C_E\) to at least one. All the rings in this step satisfy the aspect hypotheses of YM-R397. There is no change of spatial periods in (5). The full-field information there dominates the single-slice information even when the ensemble depends on the entire ring.

For \(1\le k<m/2\) take
\[
          c_{\rm sh}=1440\sinh(2),\quad
          \theta_k=k^2/(c_{\rm sh} t),\quad
          w_k=k/\sqrt{c_{\rm sh} C_E},\qquad \alpha=3/4 .
\]
Then for \(1\le w_k\le b\), YM-R388 (2) in its rectangular extension gives
\[
       z_A(m)\le\alpha z_A(m-2k)
                +(1-\alpha) C'\big(L+(b/k)^4\big) .                \tag{6}
\]
The application of (5) is at the **longer** of the two displayed periods. The constant \(C'\) includes the fixed loss from \(w_k\). No stochastic evolution at different periods has been identified.

Here is a schedule that fits the available window while keeping the power cost bounded after weighting. Let
\[
   J=\left\lceil\frac{8\log t}{|\log\alpha|}\right\rceil,\qquad
    \delta=(1-\alpha^{1/32})/8,\qquad
          k_j=\left\lfloor\delta b\,\alpha^{j/32}\right\rfloor
                                      \quad(0\le j<J).
\]
Count backward from \(m_0=s\) by \(m_{j+1}=m_j-2k_j\). Then
\[
           \sum_{j=0}^{J-1}2 k_j\le b/4,\qquad
                              m_J\ge s-b/4\ge b .
\]
Since \(J-1<8\log t/|\log\alpha|\), the expression inside the smallest floor is at least \(\delta b\,t^{-1/4}\ge\delta t^{1/4}\). Hence for all sufficiently large \(t\)
\[
         k_j\ge(\delta/2)b\,\alpha^{j/32},\qquad
                  1\le w_{k_j}\le b,\qquad 1\le k_j<m_j/2 .
\]
The last strict inequality follows also from \(m_{j+1}\ge b\). All lengths used for (6) are even. The scale at the shortest step is admissible without imposing a constant times \(b^2/t\) on every duration.

Iteration of (6) yields
\[
        z_A(s)\le \alpha^J z_A(m_J)
             +C'(1-\alpha)\sum_{j=0}^{J-1}
                          \alpha^j\big(L+(b/k_j)^4\big) .           \tag{7}
\]
The weighted powers satisfy
\[
              \sum_{j=0}^{J-1}\alpha^j(b/k_j)^4
                             \le (2/\delta)^4\sum_{j\ge0}\alpha^{7j/8}
                             \le C .
\]
The log term costs at most \(C L\). This is the reason for making the last steps in forward order the largest.

For the remaining trace a crude deterministic bound suffices. For \(V_A=x_1x_2x_3\), the ordinary Wilson face prices are in \([0,2]\), with six faces per site. Hence \(-12t m V_A\le g(m,A)\le0\) for each period \(m\ge2\). Since \(p_A=\lim_{m\to\infty}g(m,A)/m\) by the positive trace representation, we have \(p_A\ge-12t V_A\) and
\[
            0\le z_A(m_J)\le 12t m_J V_A\le C t b^4\le C t^{7/2}.
\]
With \(\alpha^J\le t^{-8}\) this term in (7) vanishes. This proves \(z_A(s)\le C L\) on the entire transverse interval. The normalized trace is nonincreasing in its time length by the spectral formula, so the bound extends to all integer \(h\ge s\), including odd \(h\). This proves (2).

### 2. Extend the window in the other axes

We detail this extension because (2) uses the time length \(s\) **inside** the comparable interval. It gives no input at length \(b\) on its lower edge. The two lengths needed below are \(s,u\) of (1), with \(u-s\ge b/3\) for large \(b\).

Use the finite moment facts of YM-R370 Section 1. In each axis, with fixed transverse triple \(A\), the increments of \(g\) increase weakly and are bounded above by \(p_A\), and the ratio of \(g\) to that length decreases weakly. The first fact follows by spectral Cauchy and monotonicity of \(z_A\), the second by monotonicity of the power sums to the reciprocal power. Taking the limit along a fourth axis in the ratio bounds in the other directions gives
\[
                 p_A/V_A\le p_{(s,s,s)}/s^3\qquad(x_i\ge s).       \tag{8}
\]
All coordinate permutations refer to the same isotropic Haar integral. Define
\[
                   q=p_{(s,s,s)}/s^3,\qquad R(N)=g(N)-q|N| .
\]
Then \(R\) is nonincreasing in every coordinate as long as all lengths are at least \(s\), by (8) and the increment bound. At the all-\(s\) corner \(0\le R(s,s,s,s)=z_{(s,s,s)}(s)\le C L\). Write \(B_0=C L\) with a common constant large enough for (2). Thus \(R(N)\le B_0\) globally in this orthant.

For each \(A\in\{s,u\}^3\), identity in the remaining axis gives
\[
          R(u,A)=\frac{u}{s}\big(R(s,A)-z_A(s)\big)+z_A(u)
                     \ge \frac{u}{s}\big(R(s,A)-B_0\big).           \tag{9}
\]
Indeed \(R(j,A)-z_A(j)=j(p_A-qV_A)\), and \(z_A(u)\ge0\). Both \(s\) and \(u\) lie in \([b,2b]\), so (2) applies to all these triples, including the all-\(u\) one. Beginning at the all-\(s\) corner, enlarge its four coordinates to \(u\) in turn. Since \(u/s\le2\), the lower bound after at most four steps is \(-30 B_0\) by the recursion \(d\mapsto2(d+1)\) starting at zero. By monotonicity
\[
                    -30 B_0\le R(N)\le B_0\qquad(s\le N_i\le u).
\]

For a single coordinate, write \(H(j)\) for \(R\) with this length \(j\) and all others fixed at least \(s\). Convexity survives subtracting a linear term. For \(v\ge u\) the secant estimate gives
\[
                H(v)\ge\frac{v-s}{u-s}H(u)
                               -\frac{v-u}{u-s}H(s).
\]
Since \(H(s)\le B_0\), the deficit \(B_0-H(v)\) is at most \((v-s)/(u-s)\) times \(B_0-H(u)\). Starting with each long coordinate truncated to \(u\) and restoring each in turn therefore gives
\[
        B_0-31B_0\!\!\prod_{i:N_i>u}\frac{N_i-s}{u-s}
                                    \le R(N)\le B_0,\qquad N_i\ge s .
                                                                         \tag{10}
\]
The empty product is one. No endpoint or parity restriction arises in this convexity step.

By time monotonicity of \(K\), for \(h\ge s\)
\[
       0\le z_A(h)\le K(h;A)\le K(s;A)=2R(s,A)-R(2s,A).
\]
The first two inequalities follow from the nonnegative decreasing normalized log trace. Monotonicity of \(K\) follows by comparing the two late increments at \(2h,2h+1\) with twice the early one at \(h\). In (10) each factor for a moving axis is at most \(3 N_i/b\). The extra time factor in \(R(2s,A)\) is bounded since \(2s\le4b\). This proves the first line of (3), allowing arbitrary longer periods \(x_i\ge s\).

Finally the ratio \(g(N)/|N|\) is bounded below by \(-12t\) and nonincreasing in each coordinate. Its simultaneous limit is the infimum over integer periods at least two, by comparison with each fixed box. In particular \(g(N)\ge p_\infty(t)|N|\) everywhere. Dividing (10) by \(|N|\) and taking this limit at fixed \(t,b\) gives
\[
                     q-C L/b^4\le p_\infty(t)\le q .
\]
Use \(R(N)\le B_0\) and \(N_i\ge s\ge b\) to obtain the second line of (3). In (4) the powers of \(L\) are \(1+6\cdot3\) and \(1+6\cdot4\), respectively, and taking the floor costs at most a fixed factor. Neither the log trace nor \(K\) changes if one subtracts a common extensive term from \(g\), provided the slope changes with it.

## Not done / not checked

GAP: The contraction uses the rectangular transverse version proved after YM-R388 (8), with fixed \(A\) throughout the recursion. Equal even transverse sides alone would not justify the mixed corners in (9). The contraction and the entropy estimates in (5)–(6) are separate inputs under review. This proof neither assumes nor obtains a size-independent terminal bound below a prescribed small threshold. In particular the first density in (4) is consistent with a total cost diverging as the spatial periods grow exponentially in \(t\). The result does not give a physical seed, continuum construction or mass gap.

## Resume here

Check the direction of the sample period in (6) and the backward indexing in (7), especially the ceiling in \(J\) and the smallest \(k_j\). In the axis extension verify that every \(z_A(s)\) in (9) uses one of the already covered triples, that the secant length \(u-s\) stays comparable to \(b\), and that the limit in (10) is taken at fixed coupling.
