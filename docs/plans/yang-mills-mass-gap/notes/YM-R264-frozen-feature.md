# YM-R264 | A finite pressure difference and motion of a single feature

## Result

Use one fundamental \(SU(2)\) Wilson transfer \(T\) on the spatial torus of sides \(2m\), with \(m=2r\ge4\). Keep the coupling \(t>0\) and the spatial torus fixed whenever changing the time length. Write \(V=(2m)^3\), \(\lambda_0\) for the top transfer eigenvalue, \(Z_n={\rm Tr}\,T^n,\ S_n=Z_n/\lambda_0^n\). Put
\[
 K_m=2\log S_m-\log S_{2m},\qquad
 D_h=\log(S_m/S_{m+r}).
\]
The subscript on \(D_h\) denotes the half-period change. Let \(\mu\) be the spatial marginal on the ordinary ring of length \(m\), and write \(\mathcal P\) for the joint law of two opposite spatial slices on this ring. For
\[
 F(x,y)=\frac{T^m(x,y)}{\sqrt{T^m(x,x)T^m(y,y)}},
 \qquad
 b=\mathbb E_{\mu\otimes\mu}F,\quad c=\mathbb E_{\mathcal P}F
\]
one has
\[
 \boxed{\quad 0<b\le 1/S_m,\qquad b c\ge e^{-2D_h}/S_m,\qquad
                         1-c\le1-e^{-2D_h}.\quad}                   \tag{1}
\]
In particular the following two estimates on one box suffice for a trace bound.
\[
 \boxed{\quad D_h\le 1/50,\qquad c-b\le2/5
                    \quad\Longrightarrow\quad K_m<1/20.\quad}       \tag{2}
\]
The test uses the normalized feature of YM-R258 at its full-period endpoint. Under this pressure hypothesis the allowed covariance can be large. Alternatively one can test that a nonzero fraction of the feature variance is lost between opposite slices. A full transfer gap estimate is unnecessary for these implications.

Section 3 estimates \(D_h\) from a **finite** list of length bits of YM-R263. The list requires \(4\mid m\) and uses \(O(1+\log(1+tV/\eta))\) inputs at tolerance \(\eta>0\). The local insertion option uses \(16\mid m\) and (8) assumes \(m\ge16\). Each changes a period by a fixed fraction, bounded away from zero. Constant accuracy for each length information along the whole list suffices. There is no top-eigenvalue input. The conditional response version requires the size-dependent bound (6). Section 4 gives a sufficient replacement for the second test in (2) using the ordinary full-field heat flow. Section 5 explains how an arbitrarily small positive fraction of heat dissipation can suffice in the limit.

## Labels

**conjectured**. Paper argument submitted for independent review. Uses the transfer conventions of YM-R258, elementary length comparisons of YM-R263 and the finite-time estimate of YM-R254. The required physical bounds remain open. No measurement or formal verification.

## Evidence

### 1. A positive row identity

For (1) and (2) it suffices that \(T\) be a real symmetric positive semidefinite transfer with continuous strictly positive kernel against a full-support reference probability on a compact slice space. The powers with exponent at least two are trace class. One may include a null space and use every positive eigenvalue with multiplicity. A real nonnegative unit eigenfunction at the top is strictly positive by the kernel. The top level is simple since any sign-changing top eigenfunction would increase its Rayleigh quotient after taking absolute values. Simplicity is unnecessary in (1) and (4), where one merely designates a first eigenvector.

Let \(dy\) denote the reference. Set \(a(y)^2=T^m(y,y)/Z_m>0\), so \(d\mu=a^2dy\). The kernel
\[
              A(x,y)=\frac{T^r(x,y)}{\sqrt{Z_m}\,a(x)a(y)}
\]
on \(L^2(\mu)\) is conjugate to \(T^r/\sqrt{Z_m}\) by multiplication by \(a\). Its operator norm is \(1/\sqrt{S_m}\). Its pointwise square is the density of \(\mathcal P\) against \(\mu\otimes\mu\) and integrates to one along each row. Its **operator** square has kernel \(F\). Thus \(0<F\le1\) and \(F(x,y)\) is the inner product of the two unit rows \(H(x)=A(x,\cdot)\) and \(H(y)\) of \(L^2(\mu)\). By the operator bound
\[
                b=\|A1\|_2^2\le1/S_m .
\]
Using the same measures in both integrations is essential. By the Hilbert–Schmidt pairing and positivity of the pointwise kernel \(F\),
\[
 \begin{split}
 \frac{e^{-D_h}}{\sqrt{S_m}}
   &=\frac{Z_{m+r}}{Z_m^{3/2}}
     ={\rm Tr}(A^3)=\int A F\,d\mu\,d\mu\\
   &\le \left(\int A(x,y)^2 F(x,y)\,d\mu(x)d\mu(y)\right)^{1/2}
                              \left(\int F\,d\mu\,d\mu\right)^{1/2}
    =\sqrt{c b}.
 \end{split}
\]
This proves (1). In particular the variance of the feature is \(v=1-b\), its opposite covariance is \(c-b\), and
\[
          \tfrac12\mathbb E_{\mathcal P}\|H(X)-H(Y)\|^2
                           =1-c\le1-e^{-2D_h}\le2D_h.               \tag{3}
\]
The feature and its centered form are constant on site gauge orbits for the projected Wilson kernel. There is no restriction to one spatial center sector.

### 2. A dichotomy from the number of thermal states

Write \(p=1-1/S_m\), \(\alpha_i=\lambda_i/\lambda_0\), with \(i=0\) for the top. If \(K_m\ge1/20\), then \(p\ge p_*=1-e^{-1/40}>1/41\), since \(K_m\le2\log S_m\). Further,
\[
 1-e^{-D_h}=\frac{\sum_{i>0}\alpha_i^m(1-\alpha_i^r)}{S_m}
      \ge p\left(1-\sqrt{\frac p{1-p}}\right).                      \tag{4}
\]
Indeed \(\alpha_i^{2r}\le S_m-1\) for each excited level. For \(1/41\le p\le9/20\) the right side exceeds \(1/50\). The function is concave there since \(p^{3/2}(1-p)^{-1/2}\) is convex by twice differentiating, so it is enough to check the endpoints. At the first, \(1/\sqrt{40}<1/6\) gives \(5/246>1/50\), and at the other \(3/\sqrt{11}<10/11\) gives \(9/220>1/50\). Consequently
\[
          D_h\le1/50,\quad K_m\ge1/20
              \quad\Longrightarrow\quad v\ge p>9/20 .
\]
Equation (3) then gives \(c-b>9/20-1/25=41/100\), proving (2). Alternatively it suffices to have \(1-c\ge v/10\) since the lower bound would exceed \(9/200>1/25\) in the excluded case.

There are two distinctions. The information from the small pressure change alone allows near-degeneracy. Conversely the covariance requirement alone has no small pressure implication, as the binary products of YM-R258 show. The two inputs in (2) can be used without an upper bound for \(S_m\).

### 3. A finite list starting at half a period

Let \(4\mid m\). For \(f(n)=\log Z_n\) write
\[
        B(n,q)=f(n)-2f(n+q)+f(n+2q)\ge0,\qquad
        d_{n,q}=\frac{\log S_n-\log S_{n+q}}q .
\]
Start at \(q=r\) and double \(q\), with \(n_q=r+q\). Stop at \(Q=2^j r\). The equality
\[
        d_{n,q}-d_{n+q,2q}=\frac{2B(n,q)+B(n+q,q)}{2q}
\]
follows by cancellation of the linear ground contribution. Since \(n_{2q}=n_q+q\), exactly
\[
 D_h=\sum_{r\le q<Q}\frac r{2q}
        \big[2B(n_q,q)+B(n_q+q,q)\big]+r\,d_{n_Q,Q},                \tag{5}
\]
where the sum runs over the chosen dyadic list. All first arguments of \(B\) are even. The sum of the weights \(r/(2q)\) is \(1-r/Q\). At Wilson face price \(t(1-{\rm ReTr}/2)\) the kernel lies between \(e^{-12tV}\) and one, by counting three electric and three magnetic prices per spatial site. Testing the constant function and using \(Z_2\le1\) gives \(\log S_2\le24tV\). Therefore
\[
      0\le r\,d_{n_Q,Q}\le\frac rQ\log S_2\le24rtV/Q .
\]
Choose the first such \(Q\ge24rtV/\eta\), for given tolerance \(\eta>0\). No estimate of \(K_Q\) is used. In particular a common bound \(B\le b_0\) on the listed inputs gives \(D_h\le3b_0+\eta\). Use \(b_0=1/160,\ \eta=1/800\) for (2).

Here are two sufficient tests with that stopping rule.

* For each \(q<Q\), choose a fair bit selecting a ring of length \(n\) or \(n+2q\) and reveal two opposite slices on the selected ring. Use \(n=n_q,n_q+q\). By YM-R263 (3)–(4) their two laws have Hellinger affinity \(e^{-B(n,q)/2}\). If the mutual information of the bit with the pair is at most \(1/1280\) nats for every comparison, then \(B(n,q)\le1/160\). The bound uses \(B\le8 I\) for \(I\le1/4\). Indeed if \(a\) is the difference of densities divided by their sum, the entropy of the posterior relative to the fair bit is at least \(a^2/2\ge (1-\sqrt{1-a^2})/2\). Average under their midpoint and use \(-\log(1-2I)\le2I/(1-2I)\).
* For the local insertion of YM-R263 assume \(16\mid m\). At either base \(n\) above take \(h=q/4\) and \(n'=n+i h,\ 0\le i\le6\). Use the ratio \(R\) and the constant \(C\) in that note, with the endpoint estimate (11) at each input. It suffices that
\[
                         R(n',h)\le\frac1{1280\,C n' V}.             \tag{6}
\]
Indeed \(n'\) and \(h\) are even and \(1/18\le h/n'\le1/4\). In YM-R263 Sections 3 and 4 take \(l=\lfloor(n'/2-h)/2\rfloor,\ k=n'/2-h-l\) and use \(T^l L_s^h T^k\) and its adjoint. For \(h\le n'/4\) and a common ordinary endpoint bound (9) of that note, its (11) gives squared length \({\cal L}^2\le ChV R(n',h)\le1/5120\) with \(C=15(C_J+C_P)\). The chord of the two normalized kernels has square \(2(1-e^{-B(n',h)/2})\le{\cal L}^2\), giving \(B(n',h)\le2{\cal L}^2\le1/2560\) by (8) there. Telescoping a difference twice gives \(B(n,q)=\sum_{i,j=0}^3B(n+(i+j)h,h)\le1/160\). There is a fixed number of insertions to test per scale. Each test concerns one integrated conditional response, with the same spatial size even when the time ring has grown much longer.

The local test avoids the small relative changes needed in the adjacent-period version of YM-R263 Section 5. It still asks for a factor \(1/(n'V)\). A bound solely on the integrated unconditioned mark variance does not imply (6).

### 4. Dissipation at one time

Let \(\mathcal L\) be the nonnegative full Wilson gradient generator, with product unit sphere metrics on the positive links. On the original ring of length \(m\), put \(f_j=H(X_j)-\mathbb E H(X_j)\) with \(X_j\) the spatial slice at time \(j\). Use the real full-field Hilbert space with feature values and put
\[
       E_s=I-e^{-s\mathcal L},\qquad
       D(s)=\langle f_0,E_s f_0\rangle,\qquad 0\le D(s)\le v.
\]
Write \(D(0)=0\). Translation invariance and the contraction \(0\preceq E_s\preceq I\) give
\[
 \begin{split}
 D(s)&=\tfrac12\langle f_0-f_r,E_s(f_0-f_r)\rangle
                                     +\langle f_0,E_s f_r\rangle\\
     &\le 1-c+\epsilon(s,\kappa)v,\qquad
 \epsilon(s,\kappa)=\min\left(1,\frac{e^{3ts(\cosh\kappa-1)}}{2\sinh(\kappa m/2)}\right).
 \end{split}                                                        \tag{7}
\]
The last term uses the finite propagation estimate YM-R254 (6) with separation \(r\) and \(\kappa>0\), componentwise. Its use only needs the full measure and the spatial support of the two functions. There is no differentiability or pointwise bound on the rows uniform in volume in this step.

In particular, at \(m\ge 16,\ \kappa=10/m,\ s=m^2/(600t)\) one has \(\epsilon<1/50\). Indeed \(\cosh\kappa-1\le\kappa^2\) for \(0\le\kappa\le1\), giving \(e^{1/2}/(2\sinh 5)<1/50\) by \(2.7<e<3\). In the excluded case of Section 2 one has \(v>9/20\). Equations (3) and (7) give \(D(s)/v<4/45+1/50<1/8\). Thus in (2) one may replace its covariance premise by
\[
                          D(m^2/(600t))\ge v/8 .                    \tag{8}
\]
One may test a Rayleigh quotient of the resolvent instead. For \(x\ge0\), \(1-e^{-x}\ge x/(1+x)\). Hence a sufficient condition in (8) is
\[
      \langle f_0,(I+s\mathcal L)^{-1} f_0\rangle\le7v/8 .
\]
For instance, use the upper comparison YM-R255 (4) at this \(s\) for the particular source \(f_0\) in place of the time average, retaining both the conditional fluctuation and the marginal term. A trial divergence in YM-R255 (6) need only save a fixed fraction of the variance here. No such divergence has been constructed.

The projection onto the time-constant functions can also be taken before this last comparison. Let \(F_0=m^{-1}\sum_j f_j\). The covariance \(\langle f_0,f_j\rangle\) is minimized at \(j=r\), by the transfer calculation of YM-R254 Section 2 applied to bounded slice functions and summing components. Thus
\[
        \|f_0-F_0\|^2=v-\|F_0\|^2\le 1-c .
\]
The resolvent of the full field commutes with time translation. Its value on \(f_0\) is at most its value on \(F_0\) plus \(1-c\). Under \(D_h\le1/50,\ K_m\ge1/20\), this error is below \(4v/45\). Consequently it suffices in (2) to bound the resolvent value on \(F_0\) by \(3v/4\), since \(3/4+4/45<7/8\). This alternative is a relative estimate with the same ring and the same fixed spatial size.

### 5. What would suffice at the physical scale

There are also finite thresholds for each \(0<\delta\le1\), with the same measures, generator and feature as above.

* If \(D_h\le\min(1/50,9\delta/40)\), the test \(1-c\ge\delta v\) implies \(K_m<1/20\).
* Choose \(z\ge1\) with \(24z e^{-z/2}/(1-e^{-2z})<\delta/2\). With \(m\ge 2z\) and \(D_h\le\min(1/50,9\delta/(1920z))\), the test \(D(m^2/t)\ge\delta v\) implies \(K_m<1/20\).

Indeed on a failure \(v>9/20\). Use \(1-c\le2D_h\) in the first case. For the second case use (9) below, dividing by \(v\) to get a strict bound below \(\delta\).

Take \(m=LM\) divisible by 16, \(t\sim a_0\log M,\ a_0>0\). Let the multiplier \(L\) range over an unbounded list of fixed values. For each such \(L\) use arbitrarily fine meshes meeting the hypotheses simultaneously. Suppose \(D_h\) tends to zero along these lists in the sense that the limit superior over the qualifying meshes for each \(L\) tends to zero as \(L\to\infty\). For example, in Section 3 take \(\eta=\eta(L)>0\) fixed at that multiplier and tending to zero. A common bound tending to zero for the length informations or for \(C n' V R(n',h)\) suffices, uniformly on the finite list for that mesh and tolerance. No exchange of the mesh limit with an infinite sum is involved.

Consider any sequence of failures \(K_m\ge1/20\) with \(D_h\to0\). Equation (4) implies \(\liminf v\ge\liminf p\ge1/2\) since the right side has a positive minimum on \([1/41,1/2-\delta]\) for every fixed small \(\delta>0\). Thus (3) gives
\[
                     \frac{c-b}{v}\longrightarrow1 .
\]
The same failure forces the centered feature to lose asymptotically **zero** fraction of its variance at heat time \(m^2/t\). Indeed take any \(z\ge1\) with \(2z\le m\). Use \(\kappa=2z/m,\ s=m^2/(24zt)\), giving \(3ts(\cosh\kappa-1)\le z/2\). By (3), (7) and concavity of \(1-e^{-s u}\) in \(s\) for every \(u\ge0\),
\[
      D(m^2/t)\le24z D(s)
         \le24z\left(2D_h+\frac{e^{-z/2}}{1-e^{-2z}}v\right).        \tag{9}
\]
First let \(m\to\infty\) along the failures for each fixed \(z\), then let \(z\to\infty\). This proves the assertion. Equivalently the fraction of squared norm above **each** fixed positive multiple of \(t/m^2\) for the full generator tends to zero, since a spectral value at least \(a t/m^2\) contributes a factor at least \(1-e^{-a}\). The converse statement about the dissipation follows by bounding the low contribution by \(a v\) and letting \(a\downarrow0\).

It follows that at the chosen multipliers and meshes either of the following assumptions with **any** fixed \(\delta>0\), together with the hypothesis on \(D_h\), gives eventual hits of \(K_m<1/20\) for all sufficiently large qualifying multipliers.

* \(1-c\ge\delta v\),
* \(D(m^2/t)\ge\delta v\).

Here an eventual hit means all sufficiently fine qualifying meshes at each sufficiently large selected \(L\), with the mesh threshold allowed to depend on \(L\) and with both bounds on the same mesh. Otherwise one could select a diagonal sequence of failures with \(D_h\to0\). At \(v=0\), (1) forces \(S_m=1\) and the hit is automatic. This conclusion also follows from an invariant full-field Poincaré coefficient at most \(C_0 m^2/t\) for any fixed finite \(C_0>0\), since this implies the second test with \(\delta=1-e^{-1/C_0}\). That is a stronger possible input. Without the small pressure change, such dissipation has no claimed implication here. The comparison (9) concerns the indicated feature only and does not assert slow relaxation of arbitrary functions.

A simple reason to keep a second test is the symmetric Markov matrix on two equiprobable signs with eigenvalues \(1\) and \(\exp(-1/m^2)\). Its kernel relative to uniform probability is \(1+e^{-1/m^2}xy\), strictly positive. Here \(S_n=1+e^{-n/m^2}\), \(K_m\to\log2\), \(D_h\to0\). Even the length bit at each fixed multiple of \(m\) loses its information by (4) of YM-R263. The feature has limiting independent variance \(1/2\) and opposite loss tending to zero. In fact its kernel is \((1+e^{-1/m}xy)/(1+e^{-1/m})\). The example concerns abstract transfers. No such approximate conservation has been shown for the Wilson trajectory.

## Not done / not checked

GAP: At physical running the finite pressure list still needs a uniform estimate. The actual normalized opposite feature must exhibit some motion, between slices or under the full heat flow, on the same boxes. Neither estimate has been proved here. The argument gives no unconditional physical seed, continuum limit or mass gap.

## Resume here

Try to control the finite list using an ordinary endpoint prediction error with the signs of YM-R263 (10). For the dissipation test, look for a nonzero contribution to a single pairing with an admissible weighted divergence. Test the sensitivity to a near-conserved discrete label before imposing uniform bounds on all functions.
