# YM-R392 | A log integral for spending a finite transfer length

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson field of YM-R391, with time period \(m=2r\), three spatial periods \(2m\), \(V=(2m)^3\), probability Haar, price \(1-\operatorname{Re}U_p\) per face and coupling \(t>0\). On this same ring let
\[
 F(s)=\Gamma_m(m^2s^2/t),\qquad
 \Gamma_m(\theta)=\sup\{I(B:X_0)-\theta\bar E\},\qquad
 \bar E=\sum_i\pi_i\int |d\sqrt{f_i}|^2d\mu .
\]
Here \(\mu\) is the full Wilson probability, \(X_0\) its time-zero spatial field, and \(B\) a finite label with joint law \(\pi_i f_i\,d\mu\). Use positive priors, smooth positive gauge-invariant densities of mean one satisfying \(\sum_i\pi_i f_i=1\), and the unit round metrics on all original links. Thus \(F\) is nonnegative and nonincreasing. All logarithms are natural except for \(\log_2\). Write \(T\) for the projected transfer at the given spatial periods,
\[
       z_j=\log {\rm Tr}(T/\|T\|)^j,\qquad K_m=2z_m-z_{2m}.
\]

Choose a positive integer \(N\), and put
\[
 c=1/4096,\qquad s_0=c/N,\qquad s_1=1/512,\qquad
 J_A(F)=\int_{s_0}^{s_1}\log^+(F(s)/A)\,ds,\qquad A>0,
\]
using \(\log^+ 0=0\). A nonincreasing majorant on this interval can be used in the test. We propose the finite implication
\[
 \boxed{\displaystyle
   m\ge4096N,\quad J_A(F)\le c\log 2
     \quad\Longrightarrow\quad
     z_m\le 12tmV\,2^{-N}+(1+\sqrt2) A .}                           \tag{1}
\]
This uses the heat of just the terminal ring. An upper bound on the mean logarithm of the projected heat return in YM-R391 also works. It is enough to exhibit the finite list of good values in Section 2. No measurement of a continuum of times is needed.

In particular take \(A=1/128,\ N=8\lceil\log_2 m\rceil,\ m=LM,\ t\sim a_0\log M\) with \(a_0>0\). A single fixed multiplier \(L\) admitting arbitrarily fine joint hits of the integral test gives arbitrarily fine hits of
\[
                   K_m<1/20<\log(53/50).                             \tag{2}
\]
A sufficient profile on the shrinking interval can grow faster than any power at its short end. For the specific one-ring iteration studied here the log integral also has a converse up to constants and truncation. The converse concerns a schedule paying for a given upper profile. It places no lower bound on a Wilson mass.

## Labels

**conjectured**. Conditional paper argument using the one-arc estimate and terminal-ring bookkeeping of YM-R391 (2), (8). No physical heat estimate, finite-size criterion beyond that strip test, measurement, or formal replay.

## Evidence

### 1. Cost as a function of the allocated distance

Order the segments **backward** from the point \(r\), with \(j=0\) adjacent to that point. A segment has integer length \(d_j+1\), \(d_j\ge9\), and factor \(0<q_j<1,\ q_j\ge14/d_j\). Keep their total length strictly below \(r\), and write \(a=r-\sum_j(d_j+1)\). In this notation YM-R391 gives
\[
 \begin{split}
 z_m &\le P z_{2a}+\sum_{j=0}^{N-1} w_j F(s'_j),\\
 s'_j&=\frac{d_j}{24m}\frac{q_j^{3/2}}{\sqrt{1-q_j}},\quad
 w_j=(1-q_j)\prod_{i<j}q_i,\quad P=\prod_j q_j .
 \end{split}                                                        \tag{3}
\]
Indeed \(m^2(s'_j)^2/t\) is precisely the heat time there. Successive substitutions into the last inequality in the time-directed list give the product over segments closer to \(r\). All spatial sides stay fixed.

The required initial estimate follows without a second heat law. For an integer \(h\ge2\) the log Wilson integral \(g(h)\) with these spatial sides is in \([-12thV,0]\) by counting six faces per site of price at most two. Thus \(\log\|T\|=\lim_{h\to\infty}g(h)/h\ge-12tV\) in the normalization with \({\rm Tr}\,T^h=e^{g(h)}\). Positive transfer with a finite second trace gives the limit by bounding the normalized trace between 1 and its value at 2. In particular \(0\le z_{2a}\le12tmV\). An available smaller initial bound can replace this price.

### 2. A quantile construction with integer lengths

Use \(q_j=1/2\). Let
\[
  h(u)=|\{s\in[s_0,s_1]: F(s)>A e^u\}|,\quad
  u_j=(j+1)\log(2)/2,\quad s_j=2c/N+h(u_j).
\]
The bars denote Lebesgue length. Layer integration and monotonicity give
\[
   \sum_{j=0}^{N-1}h(u_j)
       \le\frac{2}{\log 2}\int_0^\infty h(u)\,du
       =\frac{2 J_A(F)}{\log 2}\le2c.
\]
Consequently \(\sum s_j\le4c<s_1\). Since \(s_j>s_0+h(u_j)\), monotonicity in \(s\) gives \(F(s_j)\le A 2^{(j+1)/2}\), even if a level set has an open endpoint. The same construction applies to a nonincreasing majorant.

Set \(d_j=\lceil48m s_j\rceil\). The lower length is at least 96 under the hypothesis on \(m\). Now \(s'_j=d_j/(48m)\ge s_j\). The total length is at most \(192cm+2N<m/4\), so \(a>m/4\). This also verifies eligibility when only the rounded heat values themselves are available. In fact any list with \(s_j\ge2c/N,\ \sum s_j\le4c\) and these pointwise prices suffices. Finally
\[
          \sum_j2^{-j-1}F(s'_j)
           \le A\sum_{i\ge1}2^{-i/2}=(1+\sqrt2)A .
\]
This proves (1). In (2) the first term of (1) is at most \(96t/m^4\) and \(K_m\le2z_m\). The limiting bound \(2(1+\sqrt2)/128\) is strictly below \(1/20\). The strict logarithmic comparison follows for example from \(\log(1+x)\ge x/(1+x)\) at \(x=3/50\).

### 3. A converse for the same positive payments

Fix any nonnegative nonincreasing profile \(f\) on the positive half-line and an admissible finite schedule as in (3), now allowing variable \(q_j\). Put \(D=-\log P,\ B=\sum_j w_j f(s'_j)\). For \(0\le l<u_*\) one has
\[
 \boxed{\displaystyle
 \int_l^{u_*}\min\{D,\log^+(f(s)/A)\}\,ds
            \le \frac1{24m}\sum_j d_j+(u_*-l) B/A .}               \tag{4}
\]
To see this, split \([0,D)\) into successive intervals of lengths \(v_j=-\log q_j\) in the backward order, and set \(x(y)=s'_j\) on them. Then \(B=\int_0^D e^{-y} f(x(y))\,dy\). The set where \(f(x(y))>A e^y\) has length at most \(B/A\). Outside it, the set of \(s\) in the test interval with \(f(s)>A e^y\) has length at most \(x(y)\) by monotonicity. Integrate these estimates over \(y\). For the first term,
\[
  \int_0^D x(y)\,dy
  =\frac{1}{24m}\sum_j d_j\,\frac{v_j e^{-3v_j/2}}{\sqrt{1-e^{-v_j}}}
  \le\frac{1}{24m}\sum_j d_j .
\]
Here \(1-e^{-v}\ge v e^{-v}\) and \(\sqrt v e^{-v}\le1\). This proves (4).

For a fixed profile with \(\int_0^{u_*}\log^+(f(s)/A)\,ds=\infty\) for every \(u_*>0\), bounded weighted charges and arbitrarily large depth \(D\) are incompatible by monotone convergence. For example the profile \(\exp(c'/s)\), \(c'>0\), has that obstruction. Paying a smaller actual price, retaining the signed subtractions of YM-R391, using a bounded reference cost, or changing the arc estimate is outside this obstruction. It also does not cover schedules that replace the observation by a different one at each scale.

### 4. Physical order of quantifiers

Suppose arbitrarily large fixed multipliers \(L\) admit arbitrarily fine meshes on which the actual profile on \([c/N,1/512]\) is bounded by \(f_L(s)\). Require the bound at each hit for all scales used together. Suppose \(f_L(s)\to0\) at each fixed positive \(s\) in that range as those multipliers grow, and
\[
            \log^+(f_L(s)/A)\le g(s),\qquad g\in L^1(0,1/512).
\]
Then dominated convergence gives one fixed multiplier with the integral test on arbitrarily fine meshes. For instance a majorant
\[
       f_L(s)=C s^{-p}\exp(C s^{-\nu})\,\phi(Ls),
       \qquad 0<\nu<1,\quad p\ge0,
\]
works if \(\phi\) is nonnegative, bounded and tends to zero at infinity. This is an example of an admissible hypothesis. No such profile has been derived here. The same argument works with uniform integrability in place of pointwise domination, by truncation. An isolated good value of \(F\) at the longest scale supplies no bound at smaller arguments.

## Not done / not checked

GAP: A quantitative Wilson estimate on the interval down to a constant times \(1/\log m\) in dimensionless distance is missing. The crude absolute initial price in (1) is the reason for taking a logarithmic number of segments. Even the resulting strip test would require the remaining physical construction and transfer steps.

## Resume here

Bound the integral by controlling the widths of the expensive level sets. Estimate only the terminal-ring projected information or an upper bound for that same information. Check that the proposed estimate excludes the nonintegrable short-distance growth in Section 3.
