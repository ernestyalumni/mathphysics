# YM-R159 | Passage through every subband and the cost of a prescribed schedule

## Result

Assume the lower-length conclusion of YM-R153 and the running and mesh assumptions of YM-R154 §3. For each \(1\le u<v\le2\) and each tolerance \(\epsilon>0\), the normalized response estimate in section 2 holds on a set of multiples of four of lower logarithmic density at least \(\epsilon/(1+\epsilon)\). This set can depend on the band and tolerance. It retains the actual bare endpoint, including any additive error. A separate result tests the particular linear interpolation in YM-R155b. Success of this interpolation even along one sequence would force a one-sided additive constraint at every sufficiently late native endpoint. No such constraint on the original seed is inferred.

## Labels

**conjectured** for this paper argument. **source-claims** for the trajectory inputs. The exercise relies conditionally on the paper point-limit contradiction in YM-R153 and its transfer and stencil hypotheses. It does not supply a seed, point-limit theorem or proof of a physical mass gap. A separate Codex analyst developed the weighted summation and prefix tests.

## Evidence

### 1. Times on all the width multiples

Fix one family as in YM-R153. Write \(s_N=\log M_N\), \(\beta=\beta(N,p)\), \(c=1699/100\), and let \(K_b(t)\) be the strip cost at common bare \(t\) as in YM-R154. We use the following inputs.

* \(K_b\ge0,\ K_b(0)=0\), \(K_b\) continuously differentiable with \(D_b=K_b'\). For \(n\ge b\ge512\), \(K_b(t)\le1/17\) implies \(cK_n(t)\le(cK_b(t))^{n/b}\).
* There are \(\eta>0\) and \(p_0\) such that for each \(p\ge p_0\), for all sufficiently large \(N\) depending on \(p\), \(K_b(\beta)>1/17\) for all \(512\le b\le\eta M_N\).
* \(s_N\to\infty,\ s_{N+1}/s_N\to1,\ \beta(N,p)/s_N\to a>0\) uniformly in \(p\). We use the explicit order of WilsonData.running at November pin c1bb5a5566b2bad9d593980d470439f815895317, lean/YangMills/LatticeFields.lean lines 50–54. For each positive tolerance the mesh threshold precedes the quantifier over all periods. Use also WilsonLattice.lean lines 35–50 for reciprocal mesh, and CutoffTrajectory.lean lines 15–39 for the logarithmic step. The fixed-period first-passage bound only needs running at that period.

Choose \(1\le u<v\le2\), and put \(x=e^{-u}/c,\ y=e^{-v}/c,\ r=v/u>1\). For integers \(n\ge128\) let \(T_n\) be the first time \(K_{4n}=x\). It exists by the second input at any fixed sufficiently large \(p\) and continuity in \(t\). In particular
\[
 B_N=\lfloor\eta M_N/4\rfloor,\qquad
 T_{B_N}\le\beta(N,p)                                                  \tag{1}
\]
on the ordered tail. For \(m<n\), until and including \(T_m\) the larger cost satisfies \(cK_{4n}\le e^{-un/m}<e^{-u}\). Thus \(T_n\) is strictly increasing. At one fixed late period take the **first** \(N\) with \(M_N\ge 4n/\eta\). The preceding mesh is smaller, so the gentle mesh condition gives \(s_N\sim\log n\). In particular \(\limsup T_n/\log n\le a\), even if the first passages have a finite accumulation point.

### 2. The weighted inequality

Choose \(n_0\) with \(\lfloor n_0/r\rfloor\ge128\). At \(n\ge n_0\), until \(T_{\lfloor n/r\rfloor}\) the larger cost \(K_{4n}\) is at most \(y\) by growth. Write \(s(n)\) for the last time it equals \(y\) before \(T_n\). On \(I_n=(s(n),T_n)\) it is in \((y,x)\). Define
\[
 H_n=\sup_{t\in I_n}
 \frac{D_{4n}(t)}{K_{4n}(t)\log(1/(cK_{4n}(t)))} .
\]
It is finite and strictly positive. The primitive \(-\log\log(1/(cz))\) increases by \(\log r\) from \(y\) to \(x\), so
\[
        (\log r)/H_n\le T_n-T_{\lfloor n/r\rfloor}.                  \tag{2}
\]
The other crossings, if any, do not enter.

Write \(\delta_k=T_k-T_{k-1}\) for \(k\ge129\). In the sum of the right sides of (2) with weights \(1/n\), through \(B\), each \(\delta_k\) receives weight no larger than
\[
      \sum_{k\le n<rk}\frac1n\ \le\ \log r+\frac1k .
\]
Indeed \(\lfloor n/r\rfloor<k\) is equivalent to \(n<rk\). The endpoint errors have bounded sum by \(T_k=O(\log k)\) from section 1, since by summation by parts \(\sum_{k=129}^B\delta_k/k\) is at most \(T_B/B+\sum_{k=129}^{B-1}T_k/[k(k+1)]\). Thus
\[
 \sum_{n=n_0}^{B}\frac1{nH_n}\le T_B+O_{u,v}(1),\qquad
 \sum_{n=n_0}^{B}\frac{H_n}{n}\ \ge\
 \frac{(\sum_{n=n_0}^B1/n)^2}{T_B+O_{u,v}(1)} .                       \tag{3}
\]
The second bound follows from Cauchy–Schwarz. Here and below the constants can depend on the fixed family and subband, independently of \(N,p\). We use positive bounded errors in denominators. For \(B=B_N\), (1) and \(\beta\asymp s_N\) give
\[
 \sum_{n=n_0}^{B_N}\frac1{nH_n}\le\beta+O(1),\qquad
 \sum_{n=n_0}^{B_N}\frac{H_n}{n}\ge
 \frac{s_N^2}{\beta}-O(1)
 =\frac{s_N}{a}-\frac{\beta-a s_N}{a^2}
          +\frac{(\beta-a s_N)^2}{a^2\beta}-O(1).                      \tag{4}
\]
The exact remainder in the last identity can have an unbounded linear contribution of either sign under a leading-order assumption alone.

For every fixed \(\epsilon>0\) define the good indices by \(H_n\ge1/[(1+\epsilon)a]\). The lower limit of \(\sum_{n\le B,\ {\rm good}}1/n\) divided by \(\log B\) is at least \(\epsilon/(1+\epsilon)\). Indeed use (3) for **all** \(B\) and charge each bad index at least \((1+\epsilon)a/n\). The bare parameter of the large response need not be among the sampled native parameters.

### 3. Consequences for the observables

The same proof applies to any positive numbers \(Q_n\) satisfying (2) in place of \(H_n\). Two examples, writing \(b=4n\) and using YM-R154 (1) and YM-R155 (4), are
\[
 Q_n=\frac{96}{vy}\sup_{I_n} b^4(p_C-p_S),
 \qquad
 Q_n=\frac{24\log r}{\Psi(x)-\Psi(y)}
              \sup_{I_n} b^4\sqrt{C_b}.
\]
Here \(p_C,p_S\) are the cube and short-strip price means, \(C_b\) is an admissible opposite covariance, and \(\Psi(z)=\arccos(e^{-z/4})\). Require finite suprema, for example by using a bounded admissible choice, or use any finite dominating numbers satisfying (2). For the first expression, \(z\log(1/(cz))\ge vy\) on \([y,x]\). For the second, integrate the angle across \(I_n\). Taking \(u=1\) and \(v\downarrow1\), the corresponding limiting lower thresholds for the two unnormalized suprema as \(\epsilon\downarrow0\) are \(1/(96ace)\) and \(x/[96a\sqrt{e^{x/2}-1}]\), respectively. This means that every strictly smaller threshold is obtained on a positive lower logarithmic density for an appropriate **fixed** band and tolerance. No positive density at an exact limiting threshold and no simultaneous set across infinitely many bands is claimed.

### 4. A test of one particular path

Now additionally suppose the sufficient interpolated test (1a) of YM-R155b passes with fixed \(L\ge512,\sigma>0\) on **some sequence of native endpoints** \((N_k,p_k)\) of this same family with \(N_k\to\infty\), \(M_{N_k}\to\infty\) and \(a_{M_{N_k}}\to a\) from either side. The periods can vary. Write \(a_M=\beta/\log M\) at each passing endpoint, and \(d_+=e^{-1}/c,\ d_-=e^{-2}/c\), \(\Delta=\Psi(d_+)-\Psi(d_-)\). For all sufficiently late such passes \(a_M\le a+\sigma/2\). Every allocated integral of \(g_i=24b_i^4\sqrt{C_{b_i}}\) is at most
\[
 \frac{a+\sigma/2}{a+\sigma}\Delta .
\]
The first step starts at zero. Each later width starts at most at \(d_-\) by doubling. The prefix proof in YM-R155b therefore gives a uniform angle margin \(\sigma\Delta/[2(a+\sigma)]\) below \(\Psi(d_+)\) throughout each step. Earlier zero-duration steps do not matter.

For a fixed dyadic \(2^j>L\), take any \(0\le t<a\log(2^j/L)\). A sufficiently late passing path ends beyond \(t\) and has reached \(t\) using only widths up to \(2^j\), because its assigned endpoint there is \(a_M\log(2^j/L)\). Growth from its current width gives \(K_{2^j}(t)<d_+\). This works for each fixed \(t\) with a possibly different path. Consequently the first passage \(\tau_j\) at \(d_+\) satisfies
\[
         \tau_j\ge a\log(2^j/L),\qquad
         \frac{\tau_j}{j\log 2}\ \longrightarrow\ a .                 \tag{5}
\]
For the upper side use section 1 with \(u=1,\ n=2^{j-2}\). In particular, use \(2^j\le\eta M_N<2^{j+1}\) in (5) at **any** late native endpoint of the same family, obtaining
\[
             \beta(N,p)-a\log M_N\ge -a\log(2L/\eta).                 \tag{6}
\]
This is a lower constraint. Replacing \(\beta\) by \(a\log M\) in an upper estimate would require control in the other direction.

There is also a finite comparison that does not need the strict margin. If \((\beta,\log M)\) passes the indicated dyadic allocation using (1) at \(x=d_+\), and \((\beta',\log M')\) is any native endpoint subject to the lower-length bound with \(0\le\beta'\le\beta\), then
\[
        \log M'-(\beta'/\beta)\log M < \log(2L/\eta)
        \qquad(\beta>0).
\]
Indeed take the first step ending at or after \(\beta'\). Its width is at most \(2L M^{\beta'/\beta}\), yet has to exceed \(\eta M'\). No relation between the respective choices of trials is needed.

## Not done / not checked

GAP: no path is known to pass. Failure of (6) would rule out this prescribed interpolation under the assumptions. It would not rule out a nonlinear path, a signed test, or the physical seed. The lower bound used throughout is conditional on the hypotheses listed in YM-R153. The argument does not derive the running law or compare distinct trajectory families.

## Resume here

Check any proposed calendar against (6) and the finite comparison **before** estimating its price response. For a nonlinear interpolation use its width function in place of \(2L M^{t/\beta}\). Retain the single-width test as an alternative that does not prescribe a sequence of widths.
