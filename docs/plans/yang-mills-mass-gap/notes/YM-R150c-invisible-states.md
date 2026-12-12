# YM-R150c | Two misleading signs of a nonvacuum sector

## Result

A low spectral state can be invisible to every bounded observation. Conversely a joint two-slice law can be almost perfectly distinguishable from the product of its marginals while all individual bounded marks lose their correlations. Both examples satisfy the spectral estimates used after the Wilson step of YM-R149. Neither is a Wilson model.

## Labels

**conjectured** for these paper counterexamples in the abstract class. No numerical evidence is used.

## Evidence

Take \(M=r,\ m=M,\ n=r^2,\ L=1\) with integers \(r\to\infty\). Use counting measure and real symmetric entrywise strictly positive stochastic or normalized matrices \(W\), with largest eigenvalue one and no negative eigenvalue. For clarity, a general normalized matrix here need not be stochastic. The periodic weights are products of entries around a cycle of length \(2n\), divided by \(Z'_{2n}=\operatorname{Tr} W^{2n}\). In both examples
\[
 T_r=\operatorname{Tr}W^n-1=o(q^r),\qquad q=99/100 .
\]
Thus for all sufficiently large \(r\) the ratio \((Z'_n)^2/Z'_{2n}-1\le 2T_r+T_r^2\) is at most \((425/6796)q^r\). This checks the target-box estimate, with no claim of an underlying seed or any other spatial box.

### 1. A rare eigenstate

Take two states in the slice state space. Fix \(E>\log(100/99)\). Put \(p=e^{-Er}\), \(\Omega=(\sqrt{1-p},\sqrt p)\), \(u=(-\sqrt p,\sqrt{1-p})\), \(\lambda=e^{-E/r}\) and
\[
 W=\Omega\Omega^*+\lambda uu^*.
\]
In particular the off-diagonal entry is \((1-\lambda)\sqrt{p(1-p)}>0\). Here \(T_r=\lambda^n=p\) and \(\lambda^M=e^{-E}\). The full continuous space has a unit excited vector \([u]\) of energy \(E\). For any uniformly bounded \(f\) the excited coefficient of \(f\Omega\) is
\(\sqrt{p(1-p)}(f(2)-f(1))\to0\).
Hence the bounded sector contains only the vacuum. The quantity \(D_\gamma\) of YM-R150b is at most \(2\sqrt{p(1-p)}\).

There is an explicit eligible family outside this sector. Take \(f=u/\Omega\) componentwise so \(v_f=u\). Put \(D=p^2/(1-p)+(1-p)^2/p=\|D_f u\|^2\). The normalized second moments at periods \(n,2n\) are
\[
 \frac{1+pD}{1+p},\qquad \frac{1+p^2D}{1+p^2}.
\]
They tend to two and one. The excited exterior weight \(a_f=p^2D/(1+p^2)\) tends to zero. Thus the short-period condition suffices, and the limiting centered correlation is \(e^{-Et}\) at scaled time \(t>0\). Nevertheless the second site has marginal \((p+p^2(1-p))/(1+p^2)\) and squared mark \((1-p)/p\). Its contribution to every fixed-height clipped loss tends to one. Here \(f(2)=\sqrt{(1-p)/p}\to\infty\). The bounded-sector clipping argument does not apply and \([u]\notin\mathcal J\), since each bounded vector is orthogonal to it. This also separates the two sufficient moment tests of YM-R149.

### 2. Large joint variation without an individual witness

Use \(d=r^4\) independent binary factors with signs \(x=\pm1\), each with transition matrix
\[
 W_1(x,y)=\tfrac12(1+\lambda xy),\qquad \lambda=r^{-1/r}.
\]
For \(r\ge2\) the tensor product \(W=W_1^{\otimes d}\) is strictly positive, symmetric and positive definite. Its nonleading top eigenvalue is \(\lambda\). Here \(T_r=(1+r^{-r})^d-1\le\exp(r^{4-r})-1=o(q^r)\). Since \(\lambda^M=1/r\), the full continuous space has only the vacuum and \(\alpha(t)=0\) at every positive time.

Under the periodic law the two endpoints a lag \(M\) apart have uniform marginals. Across factors the variables \(Y_i=X_{0,i}X_{M,i}\) are independent signs of common mean
\[
 b=\frac{\lambda^M+\lambda^{2n-M}}{1+\lambda^{2n}}\ge\frac1r .
\]
Multiply the two transition powers and normalize by their cycle trace to see the identity. The inequality follows from \(\lambda^{2n-M}\ge\lambda^{2n+M}\). Under the product of the two marginals the same signs are independent with mean zero. In either law the variance of their average is at most \(1/d\). The event that this average exceeds \(1/(2r)\) has probability at least \(1-4r^2/d\) in the joint law and at most \(4r^2/d\) under the product. Thus the total variation distance, in the supremum convention, tends to one.

The test in the last paragraph inspects both slices jointly. It need not be a rectangle of events on separate slices. Equation (1) in YM-R150b restricts to such rectangles, so there is no conflict.

### 3. Distinct finite spectral infima

The two independent readers of the first two examples proposed the following additional check. Tensor the first example with a symmetric binary chain having nonleading eigenvalue \(e^{-F/r}\), \(F>E\). The new excess trace at \(n\) is \((1+e^{-Er})(1+e^{-Fr})-1=o(q^r)\). The full continuous space has four energy values \(0,E,F,E+F\), by taking the products of the two orthonormal eigenbases. There are only four bounded scalar coefficients to pass to the ultralimit. For any uniformly bounded mark the two coefficients involving the rare vector \(u\) tend to zero, by the same first-factor estimate and Cauchy–Schwarz in the binary factor. The constant and the binary sign have their full norm at positive-time projection and supply the other two basis vectors. Thus the bounded sector has threshold \(F\), strictly above the full positive threshold \(E\). Its event optimum is \(e^{-Ft}/4\), attained in the limit by the positive binary sign event, whose centered variance is \(1/4\). This also checks the factor four in YM-R150b.

## Not done / not checked

GAP: these examples separate proposed criteria in the abstract transfer class only. They neither supply nor preclude the Wilson seed, a surviving physical channel, or continuum existence.

## Resume here

Seek an overlap estimate uniform in the spatial volume or a direct lower bound for a single bounded local event, with physical time calibrated independently.
