# YM-R332 | Charge the log return to the actual starting distribution

## Result

Use the compact positive-transfer setting of YM-R331. At a fixed geometry and coupling let \(A=T/\|T\|\), \(S_j={\rm Tr}\,A^j=1+e_j\) for \(j\ge2\), and \(K_j=2\log S_j-\log S_{2j}\). Let \(m=kg\) with integers \(k,g\ge2\), and let \(\mu\) be the spatial marginal on the ordinary length-\(m\) ring. Use the **same** one-ring conditional operator \(Q\) as in YM-R331 at lag \(g\). Its density \(q\) is relative to \(\mu\), and the kernel of its \(j\)-th operator power is \(q^{[j]}(x,y)\) with the same reference. Define
\[
           H_j(Q)=\int \log q^{[j]}(x,x)\,d\mu(x).
\]
Here \(j\) counts compositions of the particular regression \(Q\). It does not change the ring or the lag used to define \(Q\).

The following comparison uses a single pair law. All constants below are independent of the dimension and the reference distribution:
\[
 \boxed{\begin{aligned}
     K_m/2\ \le\ \log S_m\ &\le H_k(Q)
                  \le \min\{\log{\rm Tr}(Q^k),H_2(Q)\},\\
     H_2(Q) &\le (\sqrt{e_m}+\sqrt{e_{2g}})^2
                       +\sqrt{S_g e_{m-g}/S_m}.
 \end{aligned}}                                                     \tag{1}
\]
Thus \(H_k(Q)<1/40\) suffices for \(K_m<1/20\), with no shorter-cost input for this direction. Conversely, for **fixed \(k\ge3\)** on any sequence with \(S_g\) bounded,
\[
              K_m\to0\quad\Longleftrightarrow\quad
                       H_k(Q)\to0\quad\Longleftrightarrow\quad
                                      H_2(Q)\to0.                  \tag{2}
\]
In particular, \(K_g\le D\) suffices for the reference bound with \(S_g\le e^D\). The upper estimate in (1) does not prove (2) for \(k=2\). The reference bound is an absolute trace bound, which can be hard to obtain.

## Labels

**conjectured**. Paper calculation using the elementary entropy identity of YM-R331 and a decomposition of a pointwise product of positive kernels. The return here belongs to the spatial pair regression of the thermal ring. It has no assumed relation to a stochastic heat operator on the full field.

## Evidence

### 1. Keep the first marginal in the entropy estimate

Consider first arbitrary positive continuous trial transitions \(R_i\) for the \(k\) successive pairs, including nonequal gaps if desired. Use the notation \(P,P_R,Q_i,\mathscr D\) of YM-R331. The first marginal of the cyclic trial law \(P_R\) has density \((R_1\cdots R_k)(x,x)/{\rm Tr}(R_1\cdots R_k)\) relative to \(\mu\). Project \(D(P\Vert P_R)\) to that marginal before using YM-R331 (3). The trace cancels, leaving
\[
 \mathscr D(Y)\le\int\log (R_1\cdots R_k)(x,x)\,d\mu(x)
             +\sum_i\int D(Q_i(x,\cdot)\Vert R_i(x,\cdot))\,d\mu(x).
                                                                    \tag{3}
\]
For completeness, taking the expectation of the log density ratio to the trial cycle gives
\[
 D(P\Vert P_R)=\log{\rm Tr}\prod_iR_i
       +\sum_i\int D(Q_i(x,\cdot)\Vert R_i(x,\cdot))\,d\mu(x)
       -\mathscr D(Y).
\]
Marginal divergence is a lower bound by the chain rule. The calculation even works for factors that are unnormalized, with the signed pair log ratios of YM-R331 (3) in place of the divergences. One can start at any chosen slice and use the least of the resulting upper bounds. For equal gaps and one repeated trial, (3) also follows by multiplying each row at the first step by the reciprocal of the trial return density at that starting point in the unnormalized formula.

Take \(R_i=Q\). By YM-R331 (1), \(\mathscr D(Y)\ge\log S_m\ge K_m/2\). This gives the first lower bounds. Jensen bounds \(H_k\) by the log of the trace. Since \(Q\) is a self-adjoint positive semidefinite Markov contraction, for any \(j\ge2\)
\[
 q^{[j]}(x,x)=\langle q(x,\cdot),Q^{j-2}q(x,\cdot)\rangle_\mu
                         \in[1,q^{[2]}(x,x)] .
\]
The lower bound retains the constant component of norm one. This proves the first line of (1).

### 2. Separate the long complementary transition

Write \(D_j(x)=A^j(x,x)\), so \(d\mu=d(x)d\sigma(x)\) with \(d=D_m/S_m\), and set \(w=\sqrt d\). Let \(\phi\) be the positive normalized top eigenfunction of \(A\) on \(L^2(\sigma)\). Put
\[
      E_j=A^j-\phi\otimes\phi,\quad
      \delta_j(x)=D_j(x)-\phi(x)^2,\quad
      a(x)=\phi(x)/\sqrt{D_m(x)} .
\]
For \(j\ge2\), \(E_j\) is a positive semidefinite continuous kernel, with diagonal \(\delta_j\ge0\) and trace \(\int\delta_j\,d\sigma=e_j\). For example use the row Gram construction of YM-R331 Section 2 on the orthogonal complement of \(\phi\). Thus \(0<a\le1\).

Multiplication by \(w\) identifies \(L^2(\mu)\) with \(L^2(\sigma)\). The conjugated operator \(\widehat Q\) has the following exact kernel, by the two-slice ring law:
\[
 \widehat Q(x,y)=\frac{A^g(x,y)A^{m-g}(x,y)}
                       {\sqrt{D_m(x)D_m(y)}}
           =(M_a A^g M_a)(x,y)+R(x,y),\qquad
 R(x,y)=\frac{A^g(x,y)E_{m-g}(x,y)}
                       {\sqrt{D_m(x)D_m(y)}}.                      \tag{4}
\]
Here \(M_a\) denotes multiplication by \(a\). The pointwise product in \(R\) is a Gram kernel by tensoring features. In particular
\[
          0\preceq R\preceq\widehat Q\preceq I,\qquad
          \|R(x,\cdot)\|_{L^2(\sigma)}^2\le R(x,x)
                             =D_g(x)\delta_{m-g}(x)/D_m(x).         \tag{5}
\]
For the row inequality \(R-R^2\) is positive semidefinite by the operator order and has continuous kernel. Its diagonal is nonnegative, as one sees by testing with normalized indicators of balls shrinking to a point and using full support. Individual entries of \(R\) need not be positive.

Let \(P_\perp=I-w\otimes w\), and \(L=M_a A^g M_a\). For the first part of (4),
\[
                \|L P_\perp\|_{\rm HS}
                                \le\sqrt{e_{2g}}+\sqrt{e_m}.         \tag{6}
\]
Indeed the excited part has Hilbert–Schmidt norm at most \(\|E_g\|_{\rm HS}=\sqrt{e_{2g}}\). The other part is \(v\otimes v\) with \(v=a\phi\), \(\|v\|_2\le1\). Since \(P_\perp\sqrt{D_m}=0\),
\[
           \|P_\perp v\|_2^2\le
            \int\frac{\delta_m^2}{D_m}\,d\sigma\le e_m.
\]
This proves (6).

### 3. A logarithm before the spatial average

For each \(x\), put
\[
    l_x=\|(L P_\perp)(x,\cdot)\|_{L^2(\sigma)}/w(x),
       \qquad r_x=\|(R P_\perp)(x,\cdot)\|_{L^2(\sigma)}/w(x) .
\]
Subtracting the constant column in the original marginal is exactly the projection on the right in these coordinates. Thus
\[
 \sqrt{q^{[2]}(x,x)-1}
      =\|q(x,\cdot)-1\|_{L^2(\mu)}
      =\|(\widehat Q P_\perp)(x,\cdot)\|_{L^2(\sigma)}/w(x)
      \le l_x+r_x .
\]
The map \(z\mapsto\log(1+z^2)\) has derivative at most one on \(z\ge0\), so \(\log q^{[2]}(x,x)\le l_x^2+r_x\). Now \(\int l_x^2\,d\mu=\|LP_\perp\|_{\rm HS}^2\), whereas the other term needs only its first moment:
\[
  \int r_x\,d\mu
        \le\int w(x)\sqrt{R(x,x)}\,d\sigma(x)
        =S_m^{-1/2}\int\sqrt{D_g\delta_{m-g}}\,d\sigma
        \le\sqrt{S_g e_{m-g}/S_m}.
\]
The identity eliminates the small marginal denominator, including on very rare rows. This proves (1).

For any \(m\), \(S_{2m}\le S_m\) implies \(e_m\le e^{K_m}-1\). By Hölder on the positive excited eigenvalues for fixed \(k\ge3\),
\[
   e_{2g}\le e_g^{(k-2)/(k-1)}e_m^{1/(k-1)},\qquad
   e_{m-g}\le e_g^{1/(k-1)}e_m^{(k-2)/(k-1)} .
\]
Both tend to zero under the hypothesis of (2) when \(K_m\to0\). This proves all directions in (2). For \(k=2\) the last exponent on \(e_m\) is zero. For growing \(k\) the exponent in the first inequality need not be bounded away from zero.

### 4. Two controls for the averaging order

First take the example of YM-R331 Section 4. Even \(m\to\infty\), \(g=2\), \(k=m/2\), \(N=\lfloor e^{\sqrt m/2}\rfloor\), \(r=e^{-1/\sqrt m}\). The reference mass of each of the \(N\) rare states is \(e^{-m^2}\) and the remaining mass is on one state. The transition is the mixture of holding with weight \(r\) and redrawing with weight \(1-r\). We have \({\rm Tr}(Q^k)\to\infty\) as proved there. But each rare marginal on the ring equals
\[
           p=(r^m+(1-r^m)e^{-m^2})/(1+N r^m).
\]
As \(q^{[k]}(x,x)\le1/\mu(\{x\})\), \(H_k(Q)\) is at most the Shannon entropy \(h_2(Np)+Np\log N\to0\). This verifies strict improvement over the repeated trace test without any short trace bound. Here \(h_2\) is binary entropy.

Next take fixed \(k>2,\ g\ge2\). On \(d\) independent fair signs use a product transfer whose single-sign eigenvalues are \(1,\ r\), \(0<r<1\). Let \(v=r^g\downarrow0\) and take integers \(d\) with \(dv^k\to0\), \(dv^2\to\infty\). The lag-\(g\) ring regression has single-sign correlation
\[
              c=(v+v^{k-1})/(1+v^k)
\]
by (4) or the two transition matrices. Thus \(H_j=d\log(1+c^j)\). Here \(H_k\to0\), and \(H_2\to\infty\). Moreover the true pair information is
\[
      \tfrac d2\big((1+c)\log(1+c)+(1-c)\log(1-c)\big)\to\infty
\]
by its quadratic expansion. The test can therefore succeed with large information at the chosen lag. The bounded reference of (2) is absent in this example.

## Not done / not checked

GAP: The quantitative condition on \(H_k\) remains unproved for the physical Wilson sequence. The converse has a bounded shorter trace hypothesis and a fixed \(k\ge3\). Neither a small cost density nor an equilibrium stochastic heat estimate supplies this hypothesis. No physical construction or mass gap follows.

## Resume here

Study the actual ring conditional log return at a few fixed fractions of the period. Test the case \(k=2\) separately. For a compressed observation retain the information lost by the channel, including any persistent sector erased at both ends.
