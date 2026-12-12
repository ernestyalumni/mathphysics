# YM-R155b | A choice of width along the coupling path

## Result

The maximum test of YM-R155 (6) is too strong under its lower-scale hypotheses. There is a different sufficient test that needs no partition values. At each coupling use an opposite-price covariance at **one chosen width**, allowing switches to larger widths. A scalar recursion gives the sharp upper envelope for the relaxed differential and growth inequalities stated here. Whether this envelope certifies a physical width remains open.

## Labels

**conjectured** paper deductions. YM-R155 provides the covariance inequality. The only finite growth input is YM-R134L/Realization, wilson_growth_wide. The impossibility statement uses YM-R153. No numerical or kernel claims.

## Evidence

### 1. A direct test along any finite list

Fix a target regulator with bare parameter \(\beta\ge0\), and a strictly increasing list of integer widths \(b_i\ge512\) divisible by four. At each width let \(g_i(t)=24 b_i^4\sqrt{C_{b_i}(t)}\) on \(0\le t\le\beta\) using any of the admissible, measurable short-period bounds of YM-R155. Assume these nonnegative functions integrable. The uncorrected finite-volume price is always a bounded choice on this interval. The regularization in YM-R155 §3a gives
\[
 |\Psi(K_{b_i}(t))-\Psi(K_{b_i}(s))|\le \int_s^t g_i,\quad s\le t.
\]
Use \(c=1699/100\). Fix \(0<x\le1/17\). Suppose
\(0=t_0\le t_1\le\cdots\le t_k=\beta\), and
\[
 \int_{t_{i-1}}^{t_i} g_i
   \le\Psi(x)-\Psi(y_i),\qquad
 y_1=0,\quad y_i=(cx)^{b_i/b_{i-1}}/c\quad(i>1).                    \tag{1}
\]
Then \(K_{b_k}(\beta)\le x\). Indeed the first cost starts at zero. If the previous cost ends at most \(x\), the finite growth bound at the **same** parameter gives the next cost at most \(y_i\) before its increment. Induction proves the assertion and gives \(K_{b_i}(t)\le x\) **throughout** step \(i\), since the integrand is nonnegative. For any earlier time apply growth from the active earlier width to get the same bound at \(b_i\). All right sides are positive. For dyadic widths and \(x=e^{-1}/c\) the budget after the first step is exactly \(\Delta\) of YM-R155. A known upper bound for \(g_i\) may replace it everywhere.

For a fixed list and these fixed allowances, taking the largest affordable endpoint at each step reaches the furthest possible parameter. The primitive of \(g_i\) is continuous and nondecreasing. Starting a step later can only increase its largest affordable endpoint, which proves the assertion by induction. If the end is reached early, remaining intervals can have zero length. The test uses no actual first-passage times of \(K\).

### 1a. A concrete target independent of the partition costs

Write \(a_M=\beta(N,p)/\log M>0\) at \(M>1\). For a fixed \(L\ge512\) put \(J=\lceil\log_2(LM)\rceil\). Use the dyadic widths \(b_j=2^j\) from \(j=9\) through \(J\). Starting at \(t_8=0\), take \(t_j=a_M\log(2^j/L)\) clipped to \([0,\beta]\). Then \(t_J=\beta\), \(b_J<2LM\), and on every nonempty interval of positive length
\[
       L\le b_j M^{-t/\beta}\le 2L,\qquad t_j-t_{j-1}\le a_M\log 2.
\]
The upper inequality on the length ratio follows from the start of the interval, the lower from its end. Thus the following one local bound would suffice on frequent native pairs. If \(a_M\le a+\epsilon\) for fixed \(\epsilon>0\), require on these intervals, almost everywhere,
\[
     b_j^8 C_{b_j}(t)\ \le\
       \left[\frac{\Delta}{24(a+\epsilon)\log 2}\right]^2.            \tag{1a}
\]
Indeed (1) holds with \(x=e^{-1}/c\) since even the first allowance is at least \(\Delta\). One can use the mean integral bound of (1) directly if there are spikes. The function \(M^{t/\beta}\) is only a chosen interpolation between the two endpoints. It is not asserted to be a physical running scale. The parameter \(\beta\) is the actual endpoint here. Using \(a\log M\) in its place could miss an unbounded remainder.

### 2. A sharp upper envelope for relaxed scalar rules

Here relax \(c\) to \(17\), so the cutoff \(A=\Psi(1/17)\) is a fixed point of
\[
 H_r(v)=\Psi\!\left((17\Psi^{-1}(v))^r/17\right),\qquad
             0\le v\le A,\quad r\ge1 .
\]
The inverse is \(\Psi^{-1}(v)=-4\log(\cos v)\). These maps are continuous, increasing, and \(H_r H_s=H_{rs}\). The variables
\[
                 v_i(t)=\min(A,\Psi(K_{b_i}(t)))
\]
start at zero and satisfy
\[
 |v_i(t)-v_i(s)|\le\int_s^t g_i,\qquad
 v_i(t)\le H_{b_i/b_{i-1}}(v_{i-1}(t)),\quad i>1.                    \tag{2}
\]
When \(v_{i-1}=A\), the second inequality just says \(v_i\le A\). Otherwise use YM-R134L and \(c^{r-1}\le17^{r-1}\). In fact \(1/c>1/17\). For \(r>1\), \(c^{r-1}(1/17)^r<1/17\). Thus using \(c\) in this clipped rule would incorrectly impose a strict bound at saturation where the previous true cost could be larger than \(1/17\). By composition these adjacent inequalities include the comparisons between any two retained widths with the relaxed constant.

Write \(G_i(t)=\int_0^t g_i\). Define
\[
 U_1(t)=\min(A,G_1(t)),\qquad
 U_i(t)=\min\left(A,\min_{0\le s\le t}
        \big[H_{b_i/b_{i-1}}(U_{i-1}(s))+G_i(t)-G_i(s)\big]\right).
                                                                         \tag{3}
\]
The minimum is attained by continuity, inductively. Every solution of the scalar conditions (2) in \([0,A]\) with zero initial data is below \(U\). Apply the earlier-level bound at \(s\), then the time inequality and minimize.

Conversely \(U\) is itself a solution. It starts at zero. Taking \(s=t\) proves the width constraint. For \(t<t'\), if \(U_i(t)<A\), use the minimizing \(s\le t\) again to bound the increase by \(G_i(t')-G_i(t)\). If saturated this upper bound is automatic. For monotonicity assume the previous level is nondecreasing. Candidates with \(s\le t\) cannot decrease, while any new candidate at \(t<s\le t'\) is at least \(H_{b_i/b_{i-1}}(U_{i-1}(t))\ge U_i(t)\). The base level is immediate. This proves monotonicity and the claimed time bound, including continuity and absolute continuity, completing the induction.

Thus (3) is the greatest profile for these **relaxed** rules. In particular
\[
               U_k(\beta)<A\quad\Longrightarrow\quad K_{b_k}(\beta)<1/17.
\]
If (1) is run with 17 throughout and \(x<1/17\), then \(U_i(t_i)\le\Psi(x)\) by induction, using \(s=t_{i-1}\) as candidate in (3) for \(i>1\). This certifies strict success of (3). Equality at \(A\) is inconclusive. This is sharpness for (2) alone. The assertion is not sharpness among Wilson transfers. The test (1) uses the slightly better constant \(c\), can retain endpoint equality and can certify some cases not covered by a strict test on (3). The two ways to budget need not be equivalent.

### 3. Order, limitations and a necessary check

To use either certificate on a physical family require \(b_k\le BM\) for one fixed finite \(B\) on frequent regulator pairs in the sense of YM-R154. The list and switches may depend on the regulator, since the resulting inequalities are pointwise. The volume-first or mesh-first ambiguity is removed by asking for arbitrarily large returned period indices, each having arbitrarily large mesh indices with that entire certificate. Use YM-R154 §2 to change from these widths to a fixed length.

Under YM-R153, if the final retained width lies in \([512,\eta M]\), the actual clipped value there is eventually \(A\). Therefore its envelope (3) must saturate, and no choice of intervals in (1) can reach the target on the same tail. More generally, at every native parameter \(\beta(N',p)\) from this same family and period that lies in step \(i\), we must have \(b_i>\eta M_{N'}\) whenever \(p\ge p_0\) and \(N'\ge N_0(p)\). The inequality follows by the prefix bound after (1), without any monotonicity of the native parameters. This also checks the direction of comparison. A certificate passing at width \(o(M)\) on those tails would contradict one of the assumptions or signal a calculation error.

For the earlier maximum condition, using the clipping interval with \(u=\log4\) in YM-R155 instead of 1 increases the necessary integral coefficient strictly. For the dyadic list at \(x=d_+\), growth from every earlier assigned width gives \(K_{b_i}\le d_-\) through the start of step \(i>1\). Thus its first upward passage through \((d_-,d_+)\) cannot begin before this start, and need not finish during its own step. Neither (7) of YM-R155 nor the shifted clipping argument forces the corresponding upper bound to fail. An interval allocated to a different width need not pay for the covariance at the old width.

## Not done / not checked

GAP: no admissible short-period bounds have been shown to pass either test at bounded physical length. One cannot infer a necessary Wilson condition by treating the flexible scalar envelope as an actual transfer family. There is also no numerical certification from a selection of sampled couplings.

## Resume here

Build analytic upper functions for the connected mark at each width. Keep exact within-step changes in the bare parameter and the terminal \(O(M)\) length. Before using a numerical approximation to (3), prove the direction of its quadrature and optimization errors. An upper bound must remain an upper bound.
